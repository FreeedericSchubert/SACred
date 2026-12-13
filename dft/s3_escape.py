"""S3 of paper/stability_plan.md: Co-escape gate for the two Co sites.

    python dft/s3_escape.py inputs     # -> runs/graphene/<site>/esc_end, esc_end_hs; list in dft/stability_s3.txt
    python dft/s3_escape.py analyse    # -> data/stability_s3.csv, data/stability_s3_gate.csv
    python dft/s3_escape.py images     # -> runs/graphene/<site>/esc_img_<k> (path images for MACE), dft/stability_s3_img.txt
    python dft/s3_escape.py images_fix # -> esc_img_<k>_fm for images without a converged SCF, dft/stability_s3_img_fm.txt
    python dft/s3_escape.py images_fix2 # -> esc_img_<k>_fm2 (fixed-moment pre-run with wider smearing), dft/stability_s3_img_fm2.txt
    python dft/s3_escape.py images_analyse  # -> data/stability_s3_img.csv (energy along the path)

Endpoint: Co as an adatom on an intact C6 hollow next to the emptied site (the final state of the xTB escape,
screen/xtb_stability.py: hexagon 4.3-6 A from the metal, closest to 5 A). Built the same way for both sites from the
DFT S0 geometries: the empty-site S0 positions (_ref/<site>_tight) plus Co above the hexagon centre (HEIGHT), Co
fixed in plane (if_pos 0 0 1, as make_inputs.escape_end) so it cannot slide back into the vacancy. Hexagon: all six
atoms C, none bonded to N or O, none fixed (the C anchor). Protocol of S2 stage A (bare protocol): Gamma relaxation
(forc 1e-3 Ry/bohr, conv_thr 1e-7), then the 3x3x1 SCF (curta/step.py scf); two spin starts, the S0 moments and the
larger start of s2_nloss.hs_start (Co 3 muB, N and O 1 muB).

Analysis: dE = E_scf(endpoint) - E_scf(Co site, <site>/bare/scf.out), same cell, same protocol; the lower spin start
counts. Barrier >= dE. Gate per window (T, t): Ea* = kT ln(NU t) (one hop in t at prefactor NU) plus MARGIN; dE above
it rules escape out (no NEB), otherwise CI-NEB. Checks: relaxation finished, Co distance from the vacancy centre
(in plane), Co height above its six C, Co neighbours, in-plane force on Co in the SCF (QE prints the unconstrained
force; large means the hollow is not a minimum there), largest lattice displacement vs the empty-site S0.
"""
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bench import DATA, final
from make_inputs import ROOT
from s1_fd import KB, structures, total_mag
from s2_nloss import GAMMA, RES_NLOSS, hs_start, scf

R_TARGET, R_MIN, R_MAX = 5.0, 4.3, 6.0   # A, in-plane distance hexagon centre - vacancy centre (as away_hollow)
HEIGHT = 1.6                            # A, Co above the ring plane (Co on the graphene hollow, PBE ~1.5-1.6 A)
BOND = 1.7                              # A, C-C / C-N / C-O bond cut-off
NU, MARGIN = 1e13, 0.5                  # 1/s, eV
WINDOWS = ((1000, 1.0), (1050, 5.0))    # degC, h: 1 h at 1000 degC; the recipe maximum, 5 h at 1050 degC
TAGS = ("", "_hs")


def sites():
    """(motif, site dir, Co-site S0 dir, Co-site S0 atoms, empty-site S0 dir, empty-site S0 atoms)."""
    s = structures()
    for (motif, base, s0, atoms, _), (ref, _, e0, empty, _) in zip(s[::2], s[1::2]):
        assert not motif.startswith("site_") and ref.startswith("site_")
        yield motif, os.path.dirname(base), s0, atoms, e0, empty


def mic(atoms, vec):
    from ase.geometry import find_mic
    return find_mic(np.atleast_2d(vec), atoms.cell, atoms.pbc)[0]


def hexagon(empty, centre, fixed):
    """Centre, ring atoms and in-plane distance of the intact C6 ring closest to R_TARGET from `centre`. Candidates:
    r_j + r_l - r_k for every C k with bonded C neighbours j, l (centre of a regular hexagon); kept if the six
    nearest atoms are C within BOND, the seventh is > 2.4 A away (no 5- or 7-ring) and no ring atom is fixed or bonded
    to N/O."""
    from ase.neighborlist import neighbor_list
    sym = np.array(empty.get_chemical_symbols())
    i, j, D = neighbor_list("ijD", empty, BOND)
    hetero = {int(a) for a, b in zip(i, j) if sym[a] == "C" and sym[b] in ("N", "O")}
    seen, best = [], None
    for k in np.where(sym == "C")[0]:
        nb = [d for a, b, d in zip(i, j, D) if a == k and sym[b] == "C"]
        for p in range(len(nb)):
            for q in range(p + 1, len(nb)):
                c = empty.positions[k] + nb[p] + nb[q]
                if any(np.linalg.norm(mic(empty, c - s)) < 0.3 for s in seen):
                    continue
                seen.append(c)
                d = np.linalg.norm(mic(empty, empty.positions - c), axis=1)
                ring = np.argsort(d)[:6]
                if (d[ring].max() > BOND or d[np.argsort(d)[6]] < 2.4 or any(sym[ring] != "C")
                        or set(ring) & (hetero | set(fixed))):
                    continue
                c = empty.positions[ring[0]] - mic(empty, empty.positions[ring[0]] - c)[0]   # unwrapped next to ring
                r = float(np.linalg.norm(mic(empty, c - centre)[0][:2]))
                if R_MIN <= r <= R_MAX and (best is None or abs(r - R_TARGET) < abs(best[2] - R_TARGET) - 1e-3):
                    best = (c, sorted(int(x) for x in ring), r)
    assert best is not None, "no intact hexagon 4.3-6 A from the site"
    return best


def endpoint_input(template, positions, symbols):
    """The Co-site S0 input as a stage-A input (Gamma, bare thresholds, no upscale) at `positions` (empty-site S0 +
    Co, Co last as in the template); if_pos flags kept, Co gets 0 0 1."""
    text = template
    for key, val in GAMMA:
        text, n = re.subn(r"(?m)^(\s*%s) = \S+$" % key, r"\g<1> = " + val, text)
        assert n == 1, key
    text = text.replace("  upscale = 10\n", "")
    text, n = re.subn(r"K_POINTS automatic\n\s*3 3 1 0 0 0\n", "K_POINTS gamma\n", text)
    assert n == 1, "K_POINTS"
    head, tail = text.split("ATOMIC_POSITIONS angstrom\n")
    old = tail.split("\n")
    nat = int(re.search(r"nat = (\d+)", head).group(1))
    assert nat == len(positions) == len(symbols)
    lines = []
    for k, (o, p, s) in enumerate(zip(old[:nat], positions, symbols)):
        el, flags = o.split()[0], o.split()[4:]
        assert el == s, (k, el, s)
        if k == nat - 1:
            assert el == "Co" and not flags
            flags = ["0", "0", "1"]
        lines.append("  %s %.10f %.10f %.10f" % (el, *p) + ("  " + " ".join(flags) if flags else ""))
    return head + "ATOMIC_POSITIONS angstrom\n" + "\n".join(lines + old[nat:])


def fixed_atoms(template):
    pos = template.split("ATOMIC_POSITIONS angstrom\n")[1].split("\n")
    nat = int(re.search(r"nat = (\d+)", template).group(1))
    return [k for k, l in enumerate(pos[:nat]) if l.split()[4:] == ["0", "0", "0"]]


def inputs():
    runs = []
    for motif, sdir, s0, atoms, e0, empty in sites():
        template = open(os.path.join(s0, "relax.in")).read()
        centre = atoms.positions[-1]                        # Co of the S0 site = vacancy centre
        c, ring, r = hexagon(empty, centre, fixed_atoms(template))
        co = c.copy()
        co[2] = empty.positions[ring, 2].mean() + HEIGHT
        pos = np.vstack([empty.positions, co])
        base = endpoint_input(template, pos, empty.get_chemical_symbols() + ["Co"])
        for tag in TAGS:
            text, moments = (base, None) if not tag else hs_start(base, motif)
            path = os.path.join(sdir, "esc_end" + tag)
            runs.append(path)
            if os.path.exists(os.path.join(path, "relax.in")):
                print("exists, kept", os.path.relpath(path, ROOT))
                continue
            os.makedirs(path)
            open(os.path.join(path, "relax.in"), "w").write(text)
            open(os.path.join(path, "resources"), "w").write(RES_NLOSS)
            meta = {"system": motif, "state": "esc_end" + tag,
                    "stage": "S3 Co-escape endpoint (Gamma relax + 3x3x1 SCF, bare protocol)",
                    "start": "empty-site S0 geometry (%s) + Co %.2f A above the C6 hollow, %s" % (
                        os.path.relpath(e0, ROOT), HEIGHT, "starting moments %s muB" % moments if moments else "S0 starting moments"),
                    "hexagon_centre_A": [round(float(x), 4) for x in c], "hexagon_atoms": ring,
                    "r_inplane_from_site_A": round(r, 3), "Co_start_A": [round(float(x), 4) for x in co],
                    "constraint": "Co if_pos 0 0 1 (as make_inputs.escape_end)",
                    "parent": os.path.relpath(os.path.join(sdir, "bare", "scf.out"), ROOT)}
            json.dump(meta, open(os.path.join(path, "meta.json"), "w"), indent=1)
            print("written %s (hexagon %s, r %.2f A)" % (os.path.relpath(path, ROOT), ring, r))
    rel = [os.path.relpath(p, os.path.dirname(ROOT)) for p in runs]
    open(os.path.join(os.path.dirname(ROOT), "stability_s3.txt"), "w").write("\n".join(rel) + "\n")
    print("S3: %d run directories (dft/stability_s3.txt)" % len(rel))


# Path images (12-08): MACE training frames between the site and the escape endpoint, and a first look at the energy
# along that route. Not a NEB: the images are IDPP-interpolated and not optimised, so the highest energy along the path
# is an upper estimate for this route only, and the escape verdict stays with the S3 gate (dE > gate).
N_SEG = 12                           # IDPP segments from the Co site (0) to the endpoint (N_SEG)
PICK = (1, 2, 3, 4, 6, 8, 10)        # images computed: denser near the site, where the MD starts


def path_images(sdir, fixed):
    """IDPP path (ASE, mic) from <site>/bare (Gamma-relaxed Co site, the parent of dE) to esc_end (lower spin start;
    both starts end in the same state); the C anchor stays fixed. Atoms in the same order in both (Co last)."""
    from ase.constraints import FixAtoms
    from ase.mep import NEB
    a, b = final(os.path.join(sdir, "bare"), "scf.out"), final(os.path.join(sdir, "esc_end"), "scf.out")
    assert a.get_chemical_symbols() == b.get_chemical_symbols() and np.allclose(a.cell, b.cell)
    # Co-N2OC: the empty-site S0 (endpoint lattice) has its anchor 0.02 A off the Co-site one; the anchor is then
    # interpolated linearly with the rest (apply_constraint=False) and held there during the IDPP optimisation.
    assert np.abs(mic(a, a.positions[fixed] - b.positions[fixed])).max() < 0.03, "anchor moved"
    images = [a] + [a.copy() for _ in range(N_SEG - 1)] + [b]
    for im in images:
        im.calc = None
        im.set_constraint(FixAtoms(fixed))
    NEB(images).interpolate(method="idpp", mic=True, apply_constraint=False)
    return images


def image_checks(im, ref):
    """Co in-plane distance from the vacancy centre (Co of the site, `ref`), Co height above its six nearest atoms,
    shortest Co-X and X-X distances (Angstrom)."""
    co = len(im) - 1
    d = im.get_distances(co, range(co), mic=True)
    six = np.argsort(d)[:6]
    dd = im.get_all_distances(mic=True)[:co, :co] + 99 * np.eye(co)
    return {"r_inplane_A": float(np.linalg.norm(mic(im, im.positions[co] - ref.positions[co])[0][:2])),
            "height_A": float(im.positions[co, 2] - im.positions[six, 2].mean()),
            "d_Co_min_A": float(d.min()), "Co_nearest": "%s%.2f" % (im[int(d.argmin())].symbol, d.min()),
            "d_XX_min_A": float(dd.min())}


def image_input(template, positions):
    """esc_end/scf.in (3x3x1, bare thresholds, S0 starting moments, tprnfor) at `positions`; if_pos flags dropped
    (single point)."""
    head, tail = template.split("ATOMIC_POSITIONS angstrom\n")
    old = tail.split("\n")
    nat = int(re.search(r"nat = (\d+)", head).group(1))
    assert nat == len(positions) and "calculation = 'scf'" in head and "tprnfor = .true." in head
    lines = ["  %s %.10f %.10f %.10f" % (o.split()[0], *p) for o, p in zip(old[:nat], positions)]
    return head + "ATOMIC_POSITIONS angstrom\n" + "\n".join(lines + old[nat:])


def images():
    runs, rows = [], []
    for motif, sdir, s0, atoms, e0, empty in sites():
        fixed = fixed_atoms(open(os.path.join(s0, "relax.in")).read())
        path_ = path_images(sdir, fixed)
        steps = [0.0] + [float(np.linalg.norm(mic(path_[0], path_[k].positions - path_[k - 1].positions), axis=1).max())
                         for k in range(1, len(path_))]
        template = open(os.path.join(sdir, "esc_end", "scf.in")).read()
        for k in range(N_SEG + 1):
            c = image_checks(path_[k], path_[0])
            rows.append(dict(system=motif, image=k, computed=k in PICK, s=k / N_SEG,
                             max_step_A=steps[k], **c))
            if k not in PICK:
                continue
            path = os.path.join(sdir, "esc_img_%02d" % k)
            runs.append(path)
            if os.path.exists(os.path.join(path, "relax.in")):
                print("exists, kept", os.path.relpath(path, ROOT))
                continue
            os.makedirs(path)
            open(os.path.join(path, "relax.in"), "w").write(image_input(template, path_[k].positions))
            open(os.path.join(path, "gamma_only"), "w").close()    # single point: done when relax.out converged
            open(os.path.join(path, "resources"), "w").write(RES_NLOSS)
            meta = {"system": motif, "state": "esc_img_%02d" % k,
                    "stage": "S3 path image (3x3x1 SCF single point, bare thresholds; MACE frames, not a NEB)",
                    "start": "IDPP image %d of %d (ASE, mic, anchor fixed) between %s and %s; S0 starting moments" % (
                        k, N_SEG, os.path.relpath(os.path.join(sdir, "bare"), ROOT),
                        os.path.relpath(os.path.join(sdir, "esc_end"), ROOT)),
                    "image": k, "n_segments": N_SEG, "s": round(k / N_SEG, 4),
                    "checks": {key: (round(v, 3) if isinstance(v, float) else v) for key, v in c.items()},
                    "parent": os.path.relpath(os.path.join(sdir, "bare", "scf.out"), ROOT)}
            json.dump(meta, open(os.path.join(path, "meta.json"), "w"), indent=1)
    import pandas as pd
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(DATA, "stability_s3_path.csv"), index=False, float_format="%.4f")
    print(df.to_string(index=False, float_format="%.2f"))
    rel = [os.path.relpath(p, os.path.dirname(ROOT)) for p in runs]
    open(os.path.join(os.path.dirname(ROOT), "stability_s3_img.txt"), "w").write("\n".join(rel) + "\n")
    print("S3 path images: %d run directories (dft/stability_s3_img.txt), path table data/stability_s3_path.csv"
          % len(rel))


# Images without a converged SCF (12-08: max_seconds reached at 600 steps of mixing beta 0.1, local-TF, ndim 16; the
# moment wandered between -4.9 and +4.2 muB). Rerun as S1 fd_bare_3: a fixed-moment SCF in relax.in (tot_magnetization
# = |m| of the nearest image with a converged first run, or of the endpoint), then the unconstrained SCF free.in from
# that density in the same job (post.sh; /dev/shm is cleared at job end). The energy is the one of free.out; it may
# land in another moment than the fixed one, which is reported, not rejected.
FM = "_fm"
RES_IMG_FM = "NTASKS=24\nMEM=24G\nHOURS=12\n"   # S1 fixed-moment SCF from atoms took 293 iterations, 4 h at 24 cores
POST_IMG_FM = """nk=1; grep -q "nspin = 2" free.in && nk=2
# free.in gets the time left in the job minus 20 min (relax.in gets HOURS from submit.sh)
left=$(squeue -h -j "$SLURM_JOB_ID" -o %L 2>/dev/null | awk -F'[-:]' '{n = NF; s = $n; if (n > 1) s += 60 * $(n-1);
    if (n > 2) s += 3600 * $(n-2); if (n > 3) s += 86400 * $(n-3); print s + 0}')
[ -n "$left" ] && [ "$left" -gt 2400 ] && sed -i "s/max_seconds = [0-9]*/max_seconds = $((left - 1200))/" free.in
mpirun pw.x -nk $nk -in free.in > free.out
grep -q "convergence has been achieved" free.out && grep -q "JOB DONE" free.out
"""


def first_run(sdir, k):
    """(energy eV, total magnetization) of the first run of image k; k = N_SEG is the endpoint (esc_end/scf.out)."""
    if k == N_SEG:
        return scf(os.path.join(sdir, "esc_end", "scf.out"))
    return scf(os.path.join(sdir, "esc_img_%02d" % k, "relax.out"))


def images_fix():
    runs = []
    for motif, sdir, *_ in sites():
        first = {k: first_run(sdir, k) for k in PICK + (N_SEG,)}
        ok = [k for k, (e, m) in first.items() if np.isfinite(e)]
        for k in PICK:
            src = os.path.join(sdir, "esc_img_%02d" % k)
            if k in ok or not os.path.exists(os.path.join(src, "relax.out")):
                continue
            ref = min(ok, key=lambda j: (abs(j - k), j))
            m = round(abs(first[ref][1]), 2)
            path = src + FM
            runs.append(path)
            if os.path.exists(os.path.join(path, "relax.in")):
                print("exists, kept", os.path.relpath(path, ROOT))
                continue
            out = open(os.path.join(src, "relax.out")).read()
            acc = re.findall(r"estimated scf accuracy\s+<\s+(\S+)", out)
            template = open(os.path.join(src, "relax.in")).read()
            assert "nspin = 2\n" in template and "tot_magnetization" not in template and "startingpot" not in template
            os.makedirs(path)
            open(os.path.join(path, "relax.in"), "w").write(
                template.replace("nspin = 2\n", "nspin = 2\n  tot_magnetization = %.2f\n" % m))
            open(os.path.join(path, "free.in"), "w").write(
                template.replace("&ELECTRONS\n", "&ELECTRONS\n  startingpot = 'file'\n"))
            open(os.path.join(path, "post.sh"), "w").write(POST_IMG_FM)
            open(os.path.join(path, "gamma_only"), "w").close()
            open(os.path.join(path, "resources"), "w").write(RES_IMG_FM)
            ref_run = "esc_end/scf.out" if ref == N_SEG else "esc_img_%02d/relax.out" % ref
            meta = {"system": motif, "state": "esc_img_%02d%s" % (k, FM),
                    "stage": "S3 path image, rerun with a fixed-moment start (energy: free.out)",
                    "start": "positions of esc_img_%02d; relax.in tot_magnetization %.2f (|m| of %s, image %d), free.in "
                             "unconstrained from that density (post.sh, same job)" % (k, m, ref_run, ref),
                    "first_run": "esc_img_%02d/relax.out: max_seconds reached, %d SCF steps, last accuracy %s Ry, "
                                 "last moment %.2f muB" % (k, len(acc), acc[-1] if acc else "-", total_mag(out)),
                    "image": k, "n_segments": N_SEG, "s": round(k / N_SEG, 4),
                    "parent": os.path.relpath(os.path.join(sdir, "bare", "scf.out"), ROOT)}
            json.dump(meta, open(os.path.join(path, "meta.json"), "w"), indent=1)
            print("written", os.path.relpath(path, ROOT), "tot_magnetization %.2f from image %d" % (m, ref))
    rel = [os.path.relpath(p, os.path.dirname(ROOT)) for p in runs]
    open(os.path.join(os.path.dirname(ROOT), "stability_s3_img_fm.txt"), "w").write("\n".join(rel) + "\n")
    print("%d run directories (dft/stability_s3_img_fm.txt)" % len(rel))


# v2 where the fixed-moment SCF stalled as well: the same pre-run with wider smearing (relax.in only, degauss
# DEGAUSS_FM2); free.in keeps 0.01 Ry, so the energy stays comparable with the other images. Directory <img>_fm2.
FIX2 = {"Co-N2OC:DV:NONC": {6: "esc_img_06_fm, job 26984197: fixed-moment SCF flat at 0.7-2e-2 Ry for ~100 of 233 "
                                "iterations, cancelled 12-08 after 2:29 h"}}
DEGAUSS_FM2 = 0.03


def images_fix2():
    import shutil
    runs = []
    for motif, sdir, *_ in sites():
        for k, why in FIX2.get(motif, {}).items():
            src = os.path.join(sdir, "esc_img_%02d%s" % (k, FM))
            path = src + "2"
            runs.append(path)
            if os.path.exists(os.path.join(path, "relax.in")):
                print("exists, kept", os.path.relpath(path, ROOT))
                continue
            inp = open(os.path.join(src, "relax.in")).read()
            assert inp.count("  degauss = 0.01\n") == 1 and "tot_magnetization" in inp
            os.makedirs(path)
            open(os.path.join(path, "relax.in"), "w").write(
                inp.replace("  degauss = 0.01\n", "  degauss = %.2f\n" % DEGAUSS_FM2))
            for f in ("free.in", "post.sh", "gamma_only", "resources"):
                shutil.copy(os.path.join(src, f), os.path.join(path, f))
            meta = json.load(open(os.path.join(src, "meta.json")))
            meta.update(state=meta["state"] + "2", fm_run=why,
                        start=meta["start"] + "; pre-run degauss %.2f Ry (free.in 0.01)" % DEGAUSS_FM2)
            json.dump(meta, open(os.path.join(path, "meta.json"), "w"), indent=1)
            print("written", os.path.relpath(path, ROOT))
    rel = [os.path.relpath(p, os.path.dirname(ROOT)) for p in runs]
    open(os.path.join(os.path.dirname(ROOT), "stability_s3_img_fm2.txt"), "w").write("\n".join(rel) + "\n")
    print("%d run directories (dft/stability_s3_img_fm2.txt)" % len(rel))


def images_analyse():
    """E(image) - E(Co site) along the IDPP path (k = 0 site, N_SEG endpoint); first run, else the _fm / _fm2 rerun."""
    import pandas as pd
    path_ = pd.read_csv(os.path.join(DATA, "stability_s3_path.csv"))
    rows = []
    for motif, sdir, *_ in sites():
        e_par, m_par = scf(os.path.join(sdir, "bare", "scf.out"))
        for k in (0,) + PICK + (N_SEG,):
            if k == 0:
                (e, m), run = (e_par, m_par), "bare/scf.out"
            elif k == N_SEG:
                (e, m), run = first_run(sdir, k), "esc_end/scf.out"
            else:
                (e, m), run = first_run(sdir, k), "esc_img_%02d/relax.out" % k
                for tag in (FM, FM + "2"):
                    if not np.isfinite(e) and os.path.isdir(os.path.join(sdir, "esc_img_%02d%s" % (k, tag))):
                        (e, m), run = scf(os.path.join(sdir, "esc_img_%02d%s" % (k, tag), "free.out")), \
                            "esc_img_%02d%s/free.out" % (k, tag)
            p = path_[(path_.system == motif) & (path_.image == k)].iloc[0]
            rows.append({"system": motif, "image": k, "s": k / N_SEG, "run": run, "converged": bool(np.isfinite(e)),
                         "E_eV": e, "dE_eV": e - e_par, "mag_muB": m, "Co_height_A": p.height_A,
                         "Co_r_inplane_A": p.r_inplane_A})
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(DATA, "stability_s3_img.csv"), index=False, float_format="%.5f")
    print(df.drop(columns=["E_eV"]).to_string(index=False, float_format="%.3f"))
    print("written data/stability_s3_img.csv")


def co_force(f, nat):
    """Total force on atom `nat` (1-based, Co) from the first force block of a pw.x output, Ry/bohr."""
    hits = re.findall(r"atom\s+%d type\s+\d+\s+force =\s+(\S+)\s+(\S+)\s+(\S+)" % nat, open(f).read())
    return np.array([float(x) for x in hits[0]]) if hits else np.full(3, np.nan)


def gates():
    out = []
    for tc, h in WINDOWS:
        kt = KB * (tc + 273.15)
        ea = kt * np.log(NU * h * 3600)
        out.append({"T_C": tc, "t_h": h, "nu_per_s": NU, "Ea_star_eV": ea, "gate_eV": ea + MARGIN})
    return out


def analyse():
    import pandas as pd
    rows = []
    for motif, sdir, s0, atoms, e0, empty in sites():
        e_par, m_par = scf(os.path.join(sdir, "bare", "scf.out"))
        for tag in TAGS:
            path = os.path.join(sdir, "esc_end" + tag)
            f = os.path.join(path, "scf.out")
            e, m = scf(f)
            relax = os.path.join(path, "relax.out")
            r = {"system": motif, "start": "hs" if tag else "S0 moments", "run": os.path.relpath(path, ROOT),
                 "relax_done": os.path.exists(relax) and "End final coordinates" in open(relax).read(),
                 "E_eV": e, "mag_muB": m, "E_parent_eV": e_par, "mag_parent_muB": m_par, "dE_eV": e - e_par}
            if np.isfinite(e):
                prod = final(path, "scf.out")
                co = len(prod) - 1
                d = prod.get_distances(co, range(co), mic=True)
                six = np.argsort(d)[:6]
                r["Co_r_inplane_A"] = float(np.linalg.norm(mic(prod, prod.positions[co] - atoms.positions[-1])[0][:2]))
                r["Co_height_A"] = prod.positions[co, 2] - prod.positions[six, 2].mean()
                r["Co_neighbours"] = " ".join("%s%.2f" % (prod[k].symbol, d[k]) for k in np.argsort(d) if d[k] < 2.4)
                r["F_Co_xy_Ry_bohr"] = float(np.linalg.norm(co_force(f, len(prod))[:2]))
                r["max_disp_lattice_A"] = float(np.linalg.norm(mic(empty, prod.positions[:co] - empty.positions),
                                                               axis=1).max())
            rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(DATA, "stability_s3.csv"), index=False, float_format="%.5f")
    g = pd.DataFrame(gates())
    best = df[np.isfinite(df.dE_eV)].groupby("system").dE_eV.min()
    summary = []
    for s in df.system.unique():
        for w in g.itertuples():
            de = best.get(s, np.nan)
            summary.append({"system": s, "T_C": w.T_C, "t_h": w.t_h, "dE_min_eV": de, "gate_eV": w.gate_eV,
                            "verdict": ("missing" if not np.isfinite(de) else
                                        "escape ruled out" if de > w.gate_eV else "CI-NEB needed")})
    pd.DataFrame(summary).to_csv(os.path.join(DATA, "stability_s3_gate.csv"), index=False, float_format="%.4f")
    print(df.drop(columns=["run", "E_eV", "E_parent_eV"]).to_string(index=False, float_format="%.3f"))
    print(pd.DataFrame(summary).to_string(index=False, float_format="%.3f"))
    print("written data/stability_s3.csv, data/stability_s3_gate.csv")


if __name__ == "__main__":
    {"inputs": inputs, "analyse": analyse, "images": images, "images_fix": images_fix,
     "images_fix2": images_fix2, "images_analyse": images_analyse, "gates": lambda: print(gates())}[
        sys.argv[1] if len(sys.argv) > 1 else "inputs"]()
