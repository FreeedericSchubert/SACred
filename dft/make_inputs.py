"""Write the pw.x run directories for a batch of graphene single-atom sites.

    python dft/make_inputs.py graphene1      # dft/runs/graphene/<motif>/{bare,H_M,H_S}/relax.in + meta.json
    python dft/make_inputs.py graphene2      # batch 2 (motifs from the PDB sweep); existing directories are kept
    python dft/make_inputs.py graphene3      # batch 3: the xTB candidates (data/xtb_selected.csv), started from the
                                             # xTB geometries, bare + the H position xTB found near-optimal
    python dft/make_inputs.py library        # the best new sites of the xTB library (data/xtb_selected_library.csv,
                                             # screen/library_next.py), started from the xTB geometries
    python dft/make_inputs.py anchors        # calibration anchors for metals with fewer than two xTB/DFT pairs
                                             # (data/xtb_selected_anchors.csv), from the xTB geometries
    python dft/make_inputs.py sample         # the seeded random sample of paper/open_questions.py (Q5,
                                             # data/xtb_selected_sample.csv): native and absent sites, xTB geometries
    python dft/make_inputs.py scf_retry      # two SCFs stuck at 1e-5 Ry: again with conv_thr 1e-5 Ry
    python dft/make_inputs.py conditions2    # the operating-condition checks of Co-N2OC for Co-N3C
    python dft/make_inputs.py convergence    # cutoff, k mesh and cell size of the headline energies (single points)
    python dft/make_inputs.py spin           # other spin states at the screen's geometries (single points)
    python dft/make_inputs.py spin_relax     # bare states that spin.py found lower: relaxed in that state
    python dft/make_inputs.py stability      # stability references of the sites with |dG_H| <= 0.3 eV so far
                                             # (data/dgh_graphene.csv): the doped vacancy without the metal and
                                             # the bulk metals (dft/runs/bulk/<M>)
    python dft/make_inputs.py conditions     # Co-N2OC under H2-evolution conditions (H on donors, H-capped sites)
    python dft/make_inputs.py neb_points     # Gamma single points on the xTB escape paths (force-field check)
    python dft/make_inputs.py points <file.extxyz> <label> [gamma|331]   # single points on external structures
    python dft/make_inputs.py orr            # O2 cross-check: OH, O, OOH on two Co sites (ORR_SITES) + H2O reference
    python dft/make_inputs.py rerelax_nb     # sites the bonding check flagged whose xTB re-relax from the fixed builder
                                             # is intact (data/xtb_rerelax_needs_pbe.csv): <state>_nb from
                                             # data/screen/xtb_rerelax/<motif>/<state>.xyz
    python dft/make_inputs.py tight          # S0 of paper/stability_plan.md: the two Co sites, their metal-free sites
                                             # and bulk Co relaxed again at 3x3x1 k with tight thresholds
    python dft/make_inputs.py b1             # B1 of the plan: Cu-N4:DV bare (new), S0 tight_bare of the N4:DV
                                             # reference sites, their empty site, bulk Fe/Cu/Zn tight

Each structure gets its own directory (one SLURM job each, see dft/curta/submit.sh). The H2 reference for
the hydrogen adsorption free energy goes to dft/runs/graphene/_ref/H2, in the same cell and settings.
"""
import json
import os
import re
import sys

import numpy as np
import pandas as pd
from ase import Atoms
from ase.build import bulk
from ase.io import read

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "materials", "graphene"))
from batches import GRAPHENE_BATCH1, GRAPHENE_BATCH2
from qe import pw_input, anchor, MOMENT
from sites import build, with_h, h_sites, C_CELL, Z_SHEET

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs")
BATCHES = {"graphene1": ("graphene", GRAPHENE_BATCH1), "graphene2": ("graphene", GRAPHENE_BATCH2)}
# bulk metal references: structure and starting lattice constants (A; relaxed with vc-relax), k mesh. Mn is left
# out until a Mn site needs it (alpha-Mn: 29 atoms per cell, non-collinear magnetism)
BULK = {"V": ("bcc", 3.00, None), "Fe": ("bcc", 2.83, None), "Co": ("hcp", 2.49, 4.02), "Ni": ("fcc", 3.52, None),
        "Cu": ("fcc", 3.63, None), "Zn": ("hcp", 2.66, 4.95), "Mo": ("bcc", 3.15, None), "W": ("bcc", 3.17, None),
        "Cr": ("bcc", 2.88, None), "Ru": ("hcp", 2.71, 4.28), "Pt": ("fcc", 3.92, None)}
KPTS_BULK = {"bcc": (16, 16, 16), "fcc": (16, 16, 16), "hcp": (16, 16, 10)}
WINDOW = 0.3            # eV: sites with |dG_H| up to this get stability references
ORR_SITES = {"Co-N4:DV": "O2 cross-check: the same site in Cho et al. 2022 (PBE-D3, U_ORR 0.95 V)",
             "Co-N2OC:DV:NONC": "O2 cross-check: best new site (xTB U_ORR 0.58 V, DFT dG_H +0.03 eV)"}
ORR_STATES = ("OH", "O", "OOH")


def dirname(motif):
    return motif.replace(":", "_").replace("=", "")


def write_run(path, atoms, meta, fixed=(), calc="relax", **pw):
    """Input + metadata of one structure; an existing directory is never overwritten (it may be running)."""
    if os.path.exists(os.path.join(path, "relax.in")):
        return
    os.makedirs(path, exist_ok=True)
    with open(os.path.join(path, "relax.in"), "w") as f:
        f.write(pw_input(atoms, calc, fixed=fixed, **pw))
    with open(os.path.join(path, "meta.json"), "w") as f:
        json.dump(meta, f, indent=1)


def h2_reference(base, cell):
    h2 = Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.75]], cell=cell, pbc=True)
    h2.positions += h2.cell.sum(axis=0) / 2 - [0, 0, C_CELL / 2 - Z_SHEET - 0.4]
    write_run(os.path.join(base, "_ref", "H2"), h2, {"motif": "H2", "state": "ref"})


def from_xtb(base, table="xtb_selected.csv", label="xTB scan"):
    """Batch 3 (and the library): the selected xTB candidates; geometries from data/screen/xtb/<motif>/<state>.xyz."""
    root = os.path.join(os.path.dirname(ROOT), "..", "data")
    sel = pd.read_csv(os.path.join(root, table))
    xtb = os.path.join(root, "screen", "xtb")
    for r in sel.itertuples():
        _, info = build(r.motif)
        d = dirname(r.motif)
        for state in ("bare", r.state):
            atoms = read(os.path.join(xtb, d, state + ".xyz"))
            fixed = [anchor(atoms, info["imetal"])]
            meta = {"motif": r.motif, "enzyme": "%s: %s dG_H %+.2f eV (%s)" % (
                        getattr(r, "label", label), "raw" if pd.isna(r.dG_H_cal) else "calibrated",
                        r.dG_H if pd.isna(r.dG_H_cal) else r.dG_H_cal, r.state),
                    "imetal": info["imetal"], "idonors": info["idonors"], "fixed": fixed, "state": state,
                    "start": "GFN2-xTB geometry"}
            if state != "bare":
                meta["ih"] = len(atoms) - 1
            write_run(os.path.join(base, d, state), atoms, meta, fixed)
    print("%d xTB candidates" % len(sel))


def stability(base):
    """Doped vacancy without the metal (_ref/site_<donors>: same cell, settings and fixed carbon, spin-polarised
    from the donors) for each site near dG_H = 0, and the bulk metals (vc-relax, energy from the relaxation,
    4 cores, 2 h). Metal formation energy and dissolution potential: dft/analyse.py."""
    dgh = pd.read_csv(os.path.join(os.path.dirname(ROOT), "..", "data", "dgh_graphene.csv"))
    new_metal = dgh.motif.str.split("-").str[0].isin(["Cr", "Ru"])    # first E_f of the proof-of-concept metals
    near = sorted({m for m in dgh[(dgh.dG_H.abs() <= WINDOW) | (new_metal & (dgh.max_M_X < 2.6))].motif
                   if ":ax=" not in m})   # axial: own ligand reference
    for motif in near:
        atoms, info = build(motif)
        fixed = [anchor(atoms, info["imetal"])]
        del atoms[info["imetal"]]          # the last atom: the other indices stay
        env = motif.split("-", 1)[1]
        moments = {atoms[i].symbol: 1 for i in info["idonors"] if atoms[i].symbol != "C"}
        meta = {"motif": env, "state": "ref", "from": motif, "idonors": info["idonors"], "fixed": fixed,
                "start": "builder geometry without the metal"}
        path = os.path.join(base, "_ref", "site_" + dirname(env))
        if not os.path.exists(path):
            print("  site_%s (from %s)" % (dirname(env), motif))
        write_run(path, atoms, meta, fixed, moments=moments)
    for metal, (struct, a, c) in BULK.items():
        path = os.path.join(ROOT, "bulk", metal)
        atoms = bulk(metal, struct, a=a, c=c) if c else bulk(metal, struct, a=a)
        write_run(path, atoms, {"motif": metal, "state": "bulk", "structure": struct}, calc="vc-relax",
                  kpts=KPTS_BULK[struct])
        open(os.path.join(path, "gamma_only"), "w").close()       # no separate SCF: energy from the vc-relax
        with open(os.path.join(path, "resources"), "w") as f:
            f.write("NTASKS=4\nMEM=4G\nHOURS=2\n")
    envs = {m.split("-", 1)[1] for m in near}
    print("%d metal-free sites for %d sites with |dG_H| <= %.1f eV, %d bulk metals" % (
        len(envs), len(near), WINDOW, len(BULK)))


def orr(base):
    """O2 cross-check: OH, O and OOH on the metal (dft/runs/graphene/<motif>/ORR_<adsorbate>), started from the
    DFT-relaxed bare site with the adsorbate where GFN2-xTB relaxed it (data/screen/xtb_reactions/graphene/<motif>,
    relative to the metal), and the H2O reference (_ref/H2O) in the same cell. Analysis: dft/orr.py."""
    xtb = os.path.join(os.path.dirname(ROOT), "..", "data", "screen", "xtb_reactions", "graphene")
    cell = None
    for motif, why in ORR_SITES.items():
        d = dirname(motif)
        bare = os.path.join(base, d, "bare")
        meta = json.load(open(os.path.join(bare, "meta.json")))
        atoms = read(os.path.join(bare, "relax.out"), format="espresso-out", index=-1)
        atoms.set_constraint()
        cell = atoms.cell
        im = meta["imetal"]
        for state in ORR_STATES:
            ax = read(os.path.join(xtb, d, state + ".xyz"))
            ads = ax[len(atoms):]
            ads.positions += atoms.positions[im] - ax.positions[im]
            a = atoms + ads
            m = dict(meta, enzyme=why, state="ORR_" + state, iads=list(range(len(atoms), len(a))),
                     start="DFT bare geometry, %s from GFN2-xTB" % state)
            write_run(os.path.join(base, d, "ORR_" + state), a, m, meta["fixed"])
    h2o = Atoms("OH2", positions=[[0, 0, 0], [0.76, 0, 0.59], [-0.76, 0, 0.59]], cell=cell, pbc=True)
    h2o.positions += h2o.cell.sum(axis=0) / 2 - [0, 0, C_CELL / 2 - Z_SHEET - 0.4]
    write_run(os.path.join(base, "_ref", "H2O"), h2o, {"motif": "H2O", "state": "ref"})
    print("%d sites x %d O intermediates + the H2O reference" % (len(ORR_SITES), len(ORR_STATES)))


def final(run):
    atoms = read(os.path.join(run, "relax.out"), format="espresso-out", index=-1)
    atoms.set_constraint()
    return atoms


def with_donor_h(atoms, donors, centre, sides, lean):
    """H on donor atoms (N-H 1.02, O-H 0.98, C-H 1.10 A), out of plane on the given side (+1 above, -1 below the
    sheet) and tilted in plane by `lean` (> 0 away from the site centre, < 0 into the vacancy, where the lone pairs
    of a metal-free site point), so H on neighbouring donors do not clash."""
    bond = {"N": 1.02, "O": 0.98, "C": 1.10, "S": 1.35}
    out = atoms.copy()
    for i, side in zip(donors, sides):
        p = atoms.positions[i]
        away = p - centre
        away[2] = 0.0
        v = lean * away / np.linalg.norm(away) + np.array([0.0, 0.0, side])
        out += Atoms("H", positions=[p + bond[atoms[i].symbol] * v / np.linalg.norm(v)])
    return out


def conditions(base):
    """Co-N2OC under H2-evolution conditions (dft/conditions.py): H on its C and on its O donor (Hdonor_C,
    Hdonor_O), H on the metal with the C donor hydrogenated (CH_HM), and the metal-free site with H on two or on all
    four donors (_ref/site_<env>_H2, _H4), the product of acid demetalation; the same with two H for Co-N4.
    All started from the relaxed DFT structures. The names do not start with H_, so dft/analyse.py leaves them out of
    the dG_H table."""
    site = os.path.join(base, "Co-N2OC_DV_NONC")
    meta = json.load(open(os.path.join(site, "bare", "meta.json")))
    im, don = meta["imetal"], meta["idonors"]                    # N, O, N, C
    bare, hm = final(os.path.join(site, "bare")), final(os.path.join(site, "H_M"))
    centre = bare.positions[im]
    common = {"motif": meta["motif"], "imetal": im, "idonors": don, "fixed": meta["fixed"]}
    why = "operating conditions: %s (Li et al. arXiv 2602.04475; Meng & Zhong, Angew. 2026)"
    for name, atoms, note in (
            ("Hdonor_C", with_donor_h(bare, [don[3]], centre, [1], 0.2), "H on the C donor"),
            ("Hdonor_O", with_donor_h(bare, [don[1]], centre, [1], 0.2), "H on the O donor"),
            ("CH_HM", with_donor_h(hm, [don[3]], centre, [-1], 0.2), "H on Co with the C donor hydrogenated (below)")):
        write_run(os.path.join(site, name), atoms, dict(common, state=name, enzyme=why % note,
                                                        ih=list(range(len(bare), len(atoms))),
                                                        start="relaxed DFT structure + H"), meta["fixed"])
    for env, donors in (("N2OC_DV_NONC", don), ("N4_DV", None)):
        ref = os.path.join(base, "_ref", "site_" + env)
        rmeta = json.load(open(os.path.join(ref, "meta.json")))
        donors = donors or rmeta["idonors"]
        out = sorted(f for f in os.listdir(ref) if f.startswith("relax.out"))
        last = "relax.out" if "relax.out" in out and "End final coordinates" in open(os.path.join(ref, "relax.out")).read() \
            else out[-1]
        empty = read(os.path.join(ref, last), format="espresso-out", index=-1)
        empty.set_constraint()
        centre = empty.positions[donors].mean(axis=0)
        n_ = [i for i in donors if empty[i].symbol == "N"]
        sets = {"H2": ([n_[0], n_[-1]], [1, -1])}
        if env == "N2OC_DV_NONC":
            sets["H4"] = (donors, [1, -1, 1, -1])
        for tag, (idx, sides) in sets.items():
            atoms = with_donor_h(empty, idx, centre, sides, -0.8)
            moments = {atoms[i].symbol: 1 for i in donors if atoms[i].symbol != "C"}
            write_run(os.path.join(base, "_ref", "site_%s_%s" % (env, tag)), atoms,
                      dict(rmeta, state="ref", motif="%s+%s" % (rmeta["motif"], tag), ih=list(range(len(empty), len(atoms))),
                           start="relaxed DFT site (%s) + H on %s" % (last, ", ".join(empty[i].symbol for i in idx))),
                      rmeta["fixed"], moments=moments)
    print("Co-N2OC: 3 runs with H on donors; metal-free sites with H: N2OC (H2, H4), N4 (H2)")


NEB_SITES = ["Zn-NS2:SV", "Ni-NS2:SV"]     # the two escapes that MD with the force field can reach (ps, ns)


def single_point(path, atoms, meta, kpts="gamma", resources="NTASKS=8\nMEM=10G\nHOURS=1\n"):
    """One pw.x single point (no relaxation, no separate SCF step: a gamma_only marker tells step.py the run is
    done once relax.out converged). kpts "gamma" as the relaxations, "331" as the energies behind dG_H."""
    atoms = atoms.copy()
    atoms.set_constraint()
    write_run(path, atoms, meta, (), calc="scf")
    inp = os.path.join(path, "relax.in")
    if kpts == "gamma":
        text = open(inp).read()
        open(inp, "w").write(text[:text.index("K_POINTS automatic")] + "K_POINTS gamma\n")
    open(os.path.join(path, "gamma_only"), "w").close()
    with open(os.path.join(path, "resources"), "w") as f:
        f.write(resources)


def neb_points(base):
    """DFT single points (Gamma point, energies and forces) on every image of the GFN2-xTB escape paths
    (data/screen/xtb_neb/<site>.xyz): <motif>/NEB_<k>. They check the force field and xTB along the path the metal
    takes out of the site, and add off-minimum configurations to the training data. 8 cores, 1 h."""
    xtb = os.path.join(os.path.dirname(ROOT), "..", "data", "screen", "xtb_neb")
    for motif in NEB_SITES:
        d = dirname(motif)
        meta = json.load(open(os.path.join(base, d, "bare", "meta.json")))
        for k, atoms in enumerate(read(os.path.join(xtb, d + ".xyz"), index=":")):
            single_point(os.path.join(base, d, "NEB_%d" % k), atoms,
                         dict(meta, state="NEB_%d" % k, image=k, start="GFN2-xTB NEB image"))
    print("NEB single points for %s" % ", ".join(NEB_SITES))


ESCAPE_SITES = ["Zn-NS2:SV", "Ni-NS2:SV", "Cu-N3:SV"]


def escape_end(base):
    """DFT escape energy: the end state of the GFN2-xTB escape path (metal as an adatom on clean graphene about 5 A
    from its emptied site, the last NEB image) relaxed in DFT -> <motif>/ESC_end. The metal may only move up and
    down (if_pos 0 0 1), so it stays on its hollow site instead of sliding back; the far carbon is fixed as in every
    run. E(ESC_end) - E(bare) is the DFT escape energy, the lower bound of the barrier (dft/conditions.py)."""
    xtb = os.path.join(os.path.dirname(ROOT), "..", "data", "screen", "xtb_neb")
    for motif in ESCAPE_SITES:
        d = dirname(motif)
        meta = json.load(open(os.path.join(base, d, "bare", "meta.json")))
        atoms = read(os.path.join(xtb, d + ".xyz"), index=-1)
        atoms.set_constraint()
        path = os.path.join(base, d, "ESC_end")
        write_run(path, atoms, dict(meta, state="ESC_end", start="last image of the GFN2-xTB escape path"),
                  meta["fixed"])
        inp = os.path.join(path, "relax.in")
        lines = open(inp).read().split("\n")
        start = lines.index("ATOMIC_POSITIONS angstrom") + 1
        k = start + meta["imetal"]
        lines[k] = lines[k].rstrip() + "  0 0 1"
        open(inp, "w").write("\n".join(lines))
        with open(os.path.join(path, "resources"), "w") as f:
            f.write("NTASKS=24\nMEM=24G\nHOURS=6\n")
    print("escape end states for %s" % ", ".join(ESCAPE_SITES))


def points(base, path, label, kpts):
    """DFT single points on structures made elsewhere, e.g. the force-field optimisation with a second sphere:
    every frame of <path> (extended XYZ; info keys motif, e.g. Co-N2OC:DV:NONC, and state, e.g. bare or H_M)
    -> dft/runs/graphene/<motif>/<label>_<state>. Same settings as every other run (dft/qe.py); 24 cores, 3 h.
    Analysis: python dft/points.py (energies, forces left on the structure, dG_H where bare and H_M exist)."""
    n = 0
    for k, atoms in enumerate(read(path, index=":")):
        motif = atoms.info.get("motif")
        state = str(atoms.info.get("state", k))
        if not motif:
            raise SystemExit("frame %d of %s has no 'motif' in its info line" % (k, path))
        meta = {"motif": motif, "state": "%s_%s" % (label, state), "label": label, "kind": state,
                "source": os.path.basename(path), "frame": k, "kpts": kpts,
                "start": "external structure (single point)",
                "info": {key: v for key, v in atoms.info.items() if isinstance(v, (str, int, float))}}
        single_point(os.path.join(base, dirname(motif), "%s_%s" % (label, state)), atoms, meta, kpts,
                     "NTASKS=24\nMEM=24G\nHOURS=3\n")
        n += 1
    print("%d single points (%s, k points %s) from %s" % (n, label, kpts, path))


SCF_RETRY = {"_ref/site_N4_DV": "5.0d-5",       # lowest estimated accuracy in 381 iterations: 1.4e-5 Ry
             "Cu-N3_SV/ESC_end": "1.0d-5",      # below 1e-5 Ry in 93 of 385 iterations
             "Fe-NOC2_DV_CCNO/bare": "5.0d-5",  # random sample: 6e-5 Ry after 294 iterations, still falling
             "Cu-O3_SV/bare": "5.0d-5"}         # random sample: relaxed in its 2nd job, SCF at 1.0e-5 Ry after 125


def scf_retry(base):
    """SCFs that did not reach conv_thr = 1e-7 Ry within the 6 h job: two oscillated at about 1e-5 Ry for 400
    iterations (their total energy varied by 1-1.5 meV over the last 150), one fell slowly to 6e-5 Ry in 294 iterations,
    one relaxed late in its second job and stood at 1e-5 Ry when the job ended (its third and last job, Q5 rule).
    Run again with a threshold they reach (dft/curta/step.py reads the scf_conv_thr file); 24 cores (faster
    iterations), 6 h."""
    for run, thr in SCF_RETRY.items():
        path = os.path.join(base, run)
        open(os.path.join(path, "scf_conv_thr"), "w").write(thr + "\n")
        with open(os.path.join(path, "resources"), "w") as f:
            f.write("NTASKS=24\nMEM=24G\nHOURS=6\n")
    print("SCF retries: %s" % ", ".join("%s (conv_thr %s Ry)" % kv for kv in SCF_RETRY.items()))


SCF_FIXMAG = {"Cr-S2O2_DV_trans/H_M_nb": "3.73",   # Gamma relax converged at 3.73 muB; 3x3x1 SCF: 38 iterations in the
              "Fe-NSO_SV/bare_nb": "3.33",         # 6 h job, moment wandered to 0.19 (Cr) / -1.26 (Fe), accuracy 0.03 Ry
              "Ni-NO2_SV/bare_nb": "-0.81",        # 12-12: Gamma relax -0.81; 3x3x1 SCF stuck at 2e-4 Ry after 82 iterations
              # 12-12 audit (data/scf_maxstep_audit.csv): 3x3x1 SCF stopped at electron_maxstep (600), moment wandered
              "Fe-SO2_SV/bare": "4.21", "Fe-O3_SV/H_M": "3.34", "Fe-NS2_SV/H_S": "-2.10"}   # Gamma relax moments
POST_FIXMAG = """# free 3x3x1 SCF from the density of the fixed-moment SCF (scf_tot_mag), in the same job (/dev/shm)
nk=1; grep -q "nspin = 2" relax.in && nk=2
grep -q tot_magnetization scf.in || exit 1
mv scf.out scf_fixed.out
sed -e '/tot_magnetization/d' -e "s/^&ELECTRONS$/&\\n  startingpot = 'file'/" scf.in > scf_free.in
mpirun pw.x -nk $nk -in scf_free.in > scf.out
grep -q "convergence has been achieved" scf.out
"""


def scf_fixmag(base):
    """Relaxed runs whose 3x3x1 SCF did not converge because the moment wandered (12-11): fixed-moment SCF at the
    Gamma-relax moment (dft/curta/step.py reads scf_tot_mag), then post.sh runs the free SCF from that density into
    scf.out, so dft/analyse.py reads it as usual (scf_fixed.out keeps the constrained run). 24 cores, 12 h."""
    for run, m in SCF_FIXMAG.items():
        path = os.path.join(base, run)
        open(os.path.join(path, "scf_tot_mag"), "w").write(m + "\n")
        open(os.path.join(path, "post.sh"), "w").write(POST_FIXMAG)
        with open(os.path.join(path, "resources"), "w") as f:
            f.write("NTASKS=24\nMEM=24G\nHOURS=12\n")
    print("fixed-moment SCF: %s" % ", ".join("%s (%s muB)" % kv for kv in SCF_FIXMAG.items()))


CONDITIONS_SITES = ["Co-N3C:DV"]    # the other site from the screen with |dG_H| <= 0.2 eV, E_f < 0 and U_diss > 0


def conditions_site(base, motif):
    """The checks of conditions() for another site, from its relaxed DFT structures: H on each donor
    (Hdonor_<element><position 1-4>), H on the metal with a C donor hydrogenated (CH_HM), and the metal-free site
    with H on its first and last N donor or on all four donors (_ref/site_<env>_H2, _H4), as for Co-N2OC.
    Analysis: dft/conditions.py."""
    site = os.path.join(base, dirname(motif))
    meta = json.load(open(os.path.join(site, "bare", "meta.json")))
    im, don = meta["imetal"], meta["idonors"]
    bare, hm = final(os.path.join(site, "bare")), final(os.path.join(site, "H_M"))
    centre = bare.positions[im]
    common = {"motif": meta["motif"], "imetal": im, "idonors": don, "fixed": meta["fixed"]}
    why = "operating conditions: %s (as for Co-N2OC; Li et al. arXiv 2602.04475; Meng & Zhong, Angew. 2026)"
    runs = [("Hdonor_%s%d" % (bare[i].symbol, k), with_donor_h(bare, [i], centre, [1], 0.2),
             "H on donor %d (%s)" % (k, bare[i].symbol)) for k, i in enumerate(don, 1)]
    c = [i for i in don if bare[i].symbol == "C"]
    if c:
        runs.append(("CH_HM", with_donor_h(hm, c[:1], centre, [-1], 0.2),
                     "H on the metal with the C donor hydrogenated (below)"))
    for name, atoms, note in runs:
        write_run(os.path.join(site, name), atoms, dict(common, state=name, enzyme=why % note,
                                                        ih=list(range(len(bare), len(atoms))),
                                                        start="relaxed DFT structure + H"), meta["fixed"])
    env = dirname(motif.split("-", 1)[1])
    ref = os.path.join(base, "_ref", "site_" + env)
    rmeta = json.load(open(os.path.join(ref, "meta.json")))
    empty = final(ref)
    donors = rmeta["idonors"]
    centre = empty.positions[donors].mean(axis=0)
    n_ = [i for i in donors if empty[i].symbol == "N"]
    for tag, (idx, sides) in {"H2": ([n_[0], n_[-1]], [1, -1]), "H4": (donors, [1, -1, 1, -1])}.items():
        atoms = with_donor_h(empty, idx, centre, sides, -0.8)
        moments = {atoms[i].symbol: 1 for i in donors if atoms[i].symbol != "C"}
        write_run(os.path.join(base, "_ref", "site_%s_%s" % (env, tag)), atoms,
                  dict(rmeta, state="ref", motif="%s+%s" % (rmeta["motif"], tag), ih=list(range(len(empty), len(atoms))),
                       start="relaxed DFT site + H on %s" % ", ".join(empty[i].symbol for i in idx)),
                  rmeta["fixed"], moments=moments)
    print("%s: %d runs with H on donors or the hydrogenated site, metal-free site with 2 and 4 H" % (motif, len(runs)))


# Numerical checks of the headline energies (dG_H, E_f): the same relaxed structures as single points with a higher
# cutoff, a denser k mesh, and in a larger cell. 9x9 is a multiple of 3 like 6x6, so graphene's K point stays on the
# mesh, and 2x2x1 k in 9x9 is the k density of 3x3x1 in 6x6. The large cell holds the relaxed 6x6 site with pristine
# graphene around it: the check measures the interaction between periodic images at a fixed local geometry.
CONV_SITES = {"Co-N2OC:DV:NONC": "N2OC_DV_NONC", "Co-N3C:DV": "N3C_DV", "Ni-N3:SV": "N3_SV"}
CONV = {"ecut60": {"ecut": (60, 480), "kpts": (3, 3, 1), "res": "NTASKS=16\nMEM=40G\nHOURS=6\n"},
        "k551": {"ecut": None, "kpts": (5, 5, 1), "res": "NTASKS=16\nMEM=32G\nHOURS=6\n"},
        "cell9": {"ecut": None, "kpts": (2, 2, 1), "res": "NTASKS=24\nMEM=80G\nHOURS=12\n", "cell": 9}}
# cell9 memory: 48 GB ran out in the first SCF iterations; pw.x estimates 57 GB, plus 13 GB of wavefunction files
# written to /dev/shm at the end (256k plane waves x 397 bands x 4 k x 2 spins) and the mixing history.
# cell9 time: 210-250 s per SCF iteration on 24 cores and 47-90 iterations for the three that converged within
# 6 h; the other three stopped at 83-99 iterations (submit.sh sets max_seconds from HOURS)
CONV_BULK = ["Co", "Ni"]
# A single point whose |total magnetization| differs from the screen's by more than 0.5 muB converged to another spin
# state: second start with a larger moment (<run>_hs), dft/convergence.py takes the lower energy.
CONV_SPIN = {"Ni-N3:SV": {("k551", "H_M"): {"Ni": 2}}}     # m -0.21 against the screen's +1.80, 0.375 eV higher


def embed(atoms, n):
    """A relaxed structure of the 6x6 cell inside an n x n cell: its atoms where they are (wrapped into the 6x6 cell, a
    quarter lattice step before the origin so atoms on lattice sites do not split) and pristine graphene of the
    builder lattice in the added rows and columns."""
    import sites
    m = sites.N_CELL
    a1, a2 = atoms.cell[0] / m, atoms.cell[1] / m
    frac = atoms.get_scaled_positions(wrap=False)
    frac[:, :2] = (frac[:, :2] + 1 / (4 * m)) % 1 - 1 / (4 * m)
    out = atoms.copy()
    out.set_constraint()
    out.positions = frac @ atoms.cell.array
    basis = [np.zeros(3), (a1 + a2) / 3]
    extra = [i * a1 + j * a2 + b for i in range(n) for j in range(n) if i >= m or j >= m for b in basis]
    out += Atoms("C%d" % len(extra), positions=np.array(extra) + [0, 0, sites.Z_SHEET])
    out.set_cell([n * a1, n * a2, atoms.cell[2]], scale_atoms=False)
    return out


def setting_point(path, atoms, meta, ecut, kpts, resources, **pw):
    """A converged-settings single point: 3x3x1-type SCF input with another cutoff and k mesh (gamma_only: the
    energy is in relax.out, as for the NEB images). An existing run keeps its input; only its resources are rewritten
    (a rerun with more memory)."""
    atoms = atoms.copy()
    atoms.set_constraint()
    if not os.path.exists(os.path.join(path, "relax.in")):
        write_run(path, atoms, meta, (), calc="scf", **pw)
        inp = os.path.join(path, "relax.in")
        text = open(inp).read().replace("K_POINTS automatic\n  3 3 1 0 0 0", "K_POINTS automatic\n  %d %d %d 0 0 0" % kpts)
        if ecut:
            text = text.replace("ecutwfc = 40\n", "ecutwfc = %d\n" % ecut[0]).replace("ecutrho = 200\n", "ecutrho = %d\n" % ecut[1])
        open(inp, "w").write(text)
        open(os.path.join(path, "gamma_only"), "w").close()
    with open(os.path.join(path, "resources"), "w") as f:
        f.write(resources)


def convergence(base):
    """Block 3 of the preprint plan: dG_H of the headline sites (bare, H_M) and the H2 reference at 60/480 Ry, with
    5x5x1 k and in the 9x9 cell; E_f at 60/480 Ry and 5x5x1 k (metal-free sites; bulk metals at 60/480 Ry).
    <motif>/conv_<setting>_<state>, _ref/H2_<setting>, _ref/site_<env>_<setting>, bulk/<M>_ecut60.
    Analysis: python dft/convergence.py."""
    n = 0
    h2 = final(os.path.join(base, "_ref", "H2"))
    for setting, s in CONV.items():
        cell = s.get("cell")
        for motif, env in CONV_SITES.items():
            d = dirname(motif)
            for state in ("bare", "H_M"):
                meta = json.load(open(os.path.join(base, d, state, "meta.json")))
                atoms = final(os.path.join(base, d, state))
                atoms = embed(atoms, cell) if cell else atoms
                setting_point(os.path.join(base, d, "conv_%s_%s" % (setting, state)), atoms,
                              dict(meta, state="conv_%s_%s" % (setting, state), setting=setting,
                                   start="relaxed DFT structure (%s), single point" % state), s["ecut"], s["kpts"], s["res"])
                n += 1
                moments = CONV_SPIN.get(motif, {}).get((setting, state))
                if moments:
                    setting_point(os.path.join(base, d, "conv_%s_%s_hs" % (setting, state)), atoms,
                                  dict(meta, state="conv_%s_%s_hs" % (setting, state), setting=setting,
                                       start="relaxed DFT structure (%s), single point, starting moments %s muB" % (
                                           state, moments)), s["ecut"], s["kpts"], s["res"], moments=moments)
                    n += 1
            if not cell:
                ref = os.path.join(base, "_ref", "site_" + env)
                rmeta = json.load(open(os.path.join(ref, "meta.json")))
                ratoms = final(ref)
                moments = {ratoms[i].symbol: 1 for i in rmeta["idonors"] if ratoms[i].symbol != "C"}   # as stability()
                setting_point(ref + "_" + setting, ratoms, dict(rmeta, setting=setting, start="relaxed metal-free site"),
                              s["ecut"], s["kpts"], s["res"], moments=moments)
                n += 1
        ref = h2.copy()
        if cell:
            ref.set_cell([cell / 6 * h2.cell[0], cell / 6 * h2.cell[1], h2.cell[2]], scale_atoms=False)
            ref.positions += (ref.cell[0] + ref.cell[1]) / 2 - (h2.cell[0] + h2.cell[1]) / 2
        setting_point(os.path.join(base, "_ref", "H2_" + setting), ref, {"motif": "H2", "state": "ref", "setting": setting},
                      s["ecut"], s["kpts"], "NTASKS=8\nMEM=12G\nHOURS=2\n")
        n += 1
    for metal in CONV_BULK:
        src = os.path.join(ROOT, "bulk", metal)
        atoms = read(os.path.join(src, "relax.out"), format="espresso-out", index=-1)
        path = os.path.join(ROOT, "bulk", metal + "_ecut60")
        if not os.path.exists(os.path.join(path, "relax.in")):
            struct = json.load(open(os.path.join(src, "meta.json")))["structure"]
            write_run(path, atoms, {"motif": metal, "state": "bulk", "structure": struct, "setting": "ecut60",
                                    "start": "vc-relaxed bulk, single point"}, calc="scf", kpts=KPTS_BULK[struct])
            inp = os.path.join(path, "relax.in")
            text = open(inp).read().replace("ecutwfc = 40\n", "ecutwfc = 60\n").replace("ecutrho = 200\n", "ecutrho = 480\n")
            open(inp, "w").write(text)
            open(os.path.join(path, "gamma_only"), "w").close()
            with open(os.path.join(path, "resources"), "w") as f:
                f.write("NTASKS=4\nMEM=8G\nHOURS=2\n")
        n += 1
    print("%d convergence single points" % n)


SPIN_SITES = ["Co-N4:DV", "Co-N2OC:DV:NONC", "Co-N3C:DV"]   # pass both filters: bare and H_M from two other starts
SPIN_RULE = (0.2, 1.0)    # bare |m| < 0.2 muB while H_M |m| >= 1 muB: the bare again from a larger start


def spin(base):
    """Block 4 of the preprint plan (rule fixed before the runs, 29 Oct 2026): does a lower spin state change dG_H?
    Single points at the relaxed geometries of the screen (3x3x1 k, energy in relax.out), <motif>/spin_<state>_<start>:
    - every DFT site whose bare state is non-magnetic (|m| < 0.2 muB) while its H_M state is magnetic (|m| >= 1 muB):
      the bare (its lowest configuration, bare_ref) from a larger start (hs);
    - the sites that pass both filters (SPIN_SITES): bare and H_M from a larger start (hs) and without spin
      polarisation (nm).
    hs: the metal one muB above its screen moment (qe.MOMENT) and 1 muB on each N, O and S. A state counts if it lies
    more than 0.05 eV below the screen's; it is then relaxed and dG_H recomputed. Analysis: python dft/spin.py."""
    dgh = pd.read_csv(os.path.join(os.path.dirname(ROOT), "..", "data", "dgh_graphene.csv"))
    h = dgh[(dgh.state == "H_M") & dgh.dG_H.notna()]
    flagged = h[(h.mag_bare.abs() < SPIN_RULE[0]) & (h.mag_H.abs() >= SPIN_RULE[1])]
    runs = [(r.motif, r.bare_ref, "hs") for r in flagged.itertuples()]
    for motif in SPIN_SITES:
        bare = h[h.motif == motif].bare_ref.iloc[0]
        runs += [(motif, state, start) for state in (bare, "H_M") for start in ("hs", "nm")]
    for motif, state, start in runs:
        d = os.path.join(base, dirname(motif))
        meta = json.load(open(os.path.join(d, state, "meta.json")))
        atoms = final(os.path.join(d, state))
        moments = hs_moments(atoms, meta, motif) if start == "hs" else {}
        name = "spin_%s_%s" % (state, start)
        setting_point(os.path.join(d, name), atoms,
                      dict(meta, state=name, start="relaxed DFT structure (%s), single point, %s" % (
                          state, "starting moments %s muB" % moments if moments else "not spin-polarised")),
                      None, (3, 3, 1), "NTASKS=16\nMEM=20G\nHOURS=6\n", moments=moments)
    print("%d spin single points: %d bare states by the rule, bare and H_M of %d sites that pass both filters" % (
        len(runs), len(flagged), len(SPIN_SITES)))


def hs_moments(atoms, meta, motif):
    """The larger start of Block 4: the metal one muB above its screen moment, 1 muB on each N, O and S."""
    moments = {atoms[i].symbol: 1 for i in meta["idonors"] if atoms[i].symbol in ("N", "O", "S")}
    moments[motif.split("-")[0]] = MOMENT[motif.split("-")[0]] + 1
    return moments


def spin_relax(base):
    """Block 4, second step: a bare state that lies more than 0.05 eV below the screen's in its spin single point
    (data/dft_spin.csv, lower) is relaxed in that state as the screen relaxes (Gamma, then the 3x3x1 SCF), from the
    screen's relaxed geometry with the same starting moments: <motif>/<bare>_<start>, a bare configuration that
    dft/analyse.py takes as the reference when it is lower."""
    spin = pd.read_csv(os.path.join(os.path.dirname(ROOT), "..", "data", "dft_spin.csv"))
    lower = spin[spin.lower.fillna(False).astype(bool)]
    for r in lower.itertuples():
        if not r.state.startswith("bare"):
            print("%s %s: an H state, not relaxed (analyse.py takes the lowest bare* only)" % (r.motif, r.state))
            continue
        d = os.path.join(base, dirname(r.motif))
        meta = json.load(open(os.path.join(d, r.state, "meta.json")))
        atoms = final(os.path.join(d, r.state))
        moments = hs_moments(atoms, meta, r.motif)
        name = "%s_%s" % (r.state, r.start)
        write_run(os.path.join(d, name), atoms, dict(meta, state=name, start=(
            "relaxed DFT structure (%s), starting moments %s muB: %.2f eV below the screen's state in a single point"
            % (r.state, moments, -r.dE))), meta["fixed"], moments=moments)
    print("%d bare states to relax in a lower spin state" % len(lower))


TIGHT_SITES = {"Co-N3C:DV": "site_N3C_DV", "Co-N2OC:DV:NONC": "site_N2OC_DV_NONC"}   # site -> metal-free site
# forces to 1e-4 Ry/bohr for the finite differences of S1; conv_thr 1e-10 Ry keeps the SCF force error ("Total SCF
# correction", 4e-4 Ry/bohr at 1e-7) well below that, and upscale 10 stops pw.x from tightening it past 1e-11 Ry
TIGHT = (("forc_conv_thr", "1.0d-4"), ("etot_conv_thr", "1.0d-5"), ("conv_thr", "1.0d-10"), ("press_conv_thr", "0.1"))


def tighten(text, calc):
    text = re.sub(r"calculation = '\S+'", "calculation = '%s'" % calc, text)
    for key, val in TIGHT:
        text = re.sub(r"(?m)^(\s*%s) = \S+$" % key, r"\g<1> = " + val, text)
    return text.replace("&IONS\n", "&IONS\n  upscale = 10\n")    # an &IONS key (in &ELECTRONS pw.x aborts)


def tight_run(path, text, meta, resources):
    """One S0 run: relax.in, meta.json, the gamma_only marker (no separate SCF: the relaxation already uses the 3x3x1
    mesh, its last energy is the result) and resources. An existing directory is never overwritten."""
    if os.path.exists(os.path.join(path, "relax.in")):
        return False
    os.makedirs(path, exist_ok=True)
    open(os.path.join(path, "relax.in"), "w").write(text)
    json.dump(meta, open(os.path.join(path, "meta.json"), "w"), indent=1)
    open(os.path.join(path, "gamma_only"), "w").close()
    open(os.path.join(path, "resources"), "w").write(resources)
    return True


def tight(base):
    """S0 of paper/stability_plan.md: geometries for the finite-difference frequencies (S1). The Gamma relaxations
    leave 0.018-0.023 Ry/bohr at the 3x3x1 mesh the energies use (their scf.out), so the two Co sites (bare) and their
    metal-free sites are relaxed again at 3x3x1 with TIGHT thresholds. Each starts from the scf.in its energy came
    from (relaxed geometry, starting moments, fixed carbon). Bulk Co: the vc-relaxed hcp cell again with TIGHT, and
    fcc Co, the stable phase above ~420 C (pyrolysis at 800-1000 C), from a = 3.52 A.
    -> <motif>/tight_bare, _ref/<site>_tight, bulk/Co_tight, bulk/Co_fcc_tight; list in dft/stability_s0.txt.
    Sites: 24 cores, 24 GB, 6 h (a relaxation that runs out of time restarts from its last geometry); bulk: 4 cores."""
    runs = []
    note = "relaxed again at 3x3x1 k with tight thresholds (S0, paper/stability_plan.md)"
    for motif, site in TIGHT_SITES.items():
        for src, dst in ((os.path.join(base, dirname(motif), "bare"), os.path.join(base, dirname(motif), "tight_bare")),
                         (os.path.join(base, "_ref", site), os.path.join(base, "_ref", site + "_tight"))):
            meta = json.load(open(os.path.join(src, "meta.json")))
            meta.update(state="tight_" + meta["state"], start="scf.in of %s (Gamma-relaxed geometry), %s" % (
                os.path.relpath(src, base), note))
            tight_run(dst, tighten(open(os.path.join(src, "scf.in")).read(), "relax"), meta,
                      "NTASKS=24\nMEM=24G\nHOURS=6\n")
            runs.append(dst)
    hcp = read(os.path.join(ROOT, "bulk", "Co", "relax.out"), format="espresso-out", index=-1)
    hcp.set_constraint()
    for name, atoms, struct, start in (("Co_tight", hcp, "hcp", "vc-relaxed hcp cell of bulk/Co"),
                                       ("Co_fcc_tight", bulk("Co", "fcc", a=3.52), "fcc", "fcc, a = 3.52 A")):
        path = os.path.join(ROOT, "bulk", name)
        tight_run(path, tighten(pw_input(atoms, "vc-relax", kpts=KPTS_BULK[struct]), "vc-relax"),
                  {"motif": "Co", "state": "bulk", "structure": struct,
                   "start": "%s, vc-relaxed with tight thresholds (S0, paper/stability_plan.md)" % start},
                  "NTASKS=4\nMEM=4G\nHOURS=2\n")
        runs.append(path)
    rel = [os.path.relpath(r, os.path.dirname(ROOT)) for r in runs]
    open(os.path.join(os.path.dirname(ROOT), "stability_s0.txt"), "w").write("\n".join(rel) + "\n")
    print("S0: %d run directories (dft/stability_s0.txt)\n  %s" % (len(rel), "\n  ".join(rel)))


B1_SITES = ("Co-N4:DV", "Fe-N4:DV", "Zn-N4:DV", "Cu-N4:DV")   # survive: Co, Fe; fail: Zn, Cu (stability_plan § B1)
B1_EMPTY = "site_N4_DV"


def closed_shell(text, scf_out):
    """nspin = 1 if the converged spin-polarised SCF has |m| < 0.05 muB per cell (empty N4 site, Zn-N4): same
    energy, and it avoids the spin oscillation that stalled the empty site's SCF below 5e-5 Ry (scf.out.stuck)."""
    m = re.findall(r"absolute magnetization\s+=\s+(\S+)", open(scf_out).read())
    if not m or float(m[-1]) >= 0.05:
        return text
    text = re.sub(r"(?m)^\s*(nspin|starting_magnetization\(\d+\)|tot_magnetization) = \S+\n", "", text)
    return text


def b1(base):
    """B1 of paper/stability_plan.md: the N4:DV reference sites with known fate, put through S0 like the Co sites.
    Round 1: Cu-N4:DV bare (new; builder geometry, Gamma relax + 3x3x1 SCF as every screen site); tight_bare for
    Co-, Fe-, Zn-N4:DV and the shared empty site from their scf.in (tighten() as S0); bulk Fe, Cu, Zn again with
    TIGHT from their vc-relaxed cells (the S1 metal reference, as bulk/Co_tight). Cu-N4:DV tight_bare follows its
    bare run (round 2: rerun this batch). -> dft/stability_b1.txt."""
    runs = []
    note = "relaxed again at 3x3x1 k with tight thresholds (S0 protocol, B1 of paper/stability_plan.md)"
    for motif in B1_SITES:
        d = os.path.join(base, dirname(motif))
        if not os.path.exists(os.path.join(d, "bare", "relax.in")):
            atoms, info = build(motif)
            fixed = [anchor(atoms, info["imetal"])]
            write_run(os.path.join(d, "bare"), atoms, {
                "motif": motif, "enzyme": "B1 reference site (known fate in pyrolysis, paper/stability_plan.md)",
                "imetal": info["imetal"], "idonors": info["idonors"], "fixed": fixed, "state": "bare",
                "start": "builder geometry"}, fixed)
            runs.append(os.path.join(d, "bare"))
            continue
        src = os.path.join(d, "bare")
        if not os.path.exists(os.path.join(src, "scf.out")):
            print("  %s: bare not finished, tight_bare in the next round" % motif)
            continue
        runs.append(os.path.join(d, "tight_bare"))
    empty = os.path.join(base, "_ref", B1_EMPTY)
    runs.append(os.path.join(base, "_ref", B1_EMPTY + "_tight"))
    for dst in runs:
        if not dst.endswith("_tight") and not dst.endswith("tight_bare"):
            continue
        # own name for the empty site: reusing src here gave _ref/site_N4_DV_tight the last motif's input (Zn-N4, 12-12)
        src = os.path.join(os.path.dirname(dst), "bare") if dst.endswith("tight_bare") else empty
        meta = json.load(open(os.path.join(src, "meta.json")))
        meta.update(state="tight_" + meta["state"], start="scf.in of %s (Gamma-relaxed geometry), %s" % (
            os.path.relpath(src, base), note))
        text = closed_shell(tighten(open(os.path.join(src, "scf.in")).read(), "relax"), os.path.join(src, "scf.out"))
        tight_run(dst, text, meta, "NTASKS=24\nMEM=24G\nHOURS=6\n")
    for metal in ("Fe", "Cu", "Zn"):
        struct = BULK[metal][0]
        atoms = read(os.path.join(ROOT, "bulk", metal, "relax.out"), format="espresso-out", index=-1)
        atoms.set_constraint()
        path = os.path.join(ROOT, "bulk", metal + "_tight")
        tight_run(path, tighten(pw_input(atoms, "vc-relax", kpts=KPTS_BULK[struct]), "vc-relax"),
                  {"motif": metal, "state": "bulk", "structure": struct,
                   "start": "vc-relaxed %s cell of bulk/%s, vc-relaxed with tight thresholds (B1 S0)" % (
                       struct, metal)}, "NTASKS=4\nMEM=4G\nHOURS=2\n")
        runs.append(path)
    rel = [os.path.relpath(r, os.path.dirname(ROOT)) for r in runs]
    open(os.path.join(os.path.dirname(ROOT), "stability_b1.txt"), "w").write("\n".join(rel) + "\n")
    print("B1: %d run directories (dft/stability_b1.txt)\n  %s" % (len(rel), "\n  ".join(rel)))


def rerelax_nb(base):
    """PBE-D3 re-relax of the flagged sites (12-11): new start geometries from the fixed builder, relaxed in xTB
    (screen/xtb_rerelax.py). <motif>/bare_nb and/or <motif>/<H state>_nb (nb = new builder); dft/analyse.py takes the
    lowest bare* as the reference and every H_* as an H state, so the old runs stay and the new ones join them."""
    data = os.path.join(os.path.dirname(ROOT), "..", "data")
    t = pd.read_csv(os.path.join(data, "xtb_rerelax_needs_pbe.csv"))
    t = t[t.action.str.startswith("PBE")]
    xtb = os.path.join(data, "screen", "xtb_rerelax")
    todo = set()
    for r in t.itertuples():
        if "bare" in r.action:
            todo.add((r.motif, "bare"))
        if r.action.endswith("H"):
            todo.add((r.motif, r.state))
    for motif, state in sorted(todo):
        _, info = build(motif)
        d = dirname(motif)
        atoms = read(os.path.join(xtb, d, state + ".xyz"))
        fixed = [anchor(atoms, info["imetal"])]
        meta = {"motif": motif, "enzyme": "re-relax of a site the bonding check flagged (fixed builder, 12-11)",
                "imetal": info["imetal"], "idonors": info["idonors"], "fixed": fixed, "state": state + "_nb",
                "start": "GFN2-xTB geometry from the fixed builder (data/screen/xtb_rerelax)"}
        if state != "bare":
            meta["ih"] = len(atoms) - 1
        write_run(os.path.join(base, d, state + "_nb"), atoms, meta, fixed)
        print("  %s/%s_nb" % (d, state))
    print("%d structures of %d motifs" % (len(todo), len({m for m, _ in todo})))


def main(batch):
    if batch == "rerelax_nb":
        rerelax_nb(os.path.join(ROOT, "graphene"))
        return
    if batch == "tight":
        tight(os.path.join(ROOT, "graphene"))
        return
    if batch == "b1":
        b1(os.path.join(ROOT, "graphene"))
        return
    if batch == "scf_fixmag":
        scf_fixmag(os.path.join(ROOT, "graphene"))
        return
    if batch == "scf_retry":
        scf_retry(os.path.join(ROOT, "graphene"))
        return
    if batch == "conditions2":
        for motif in CONDITIONS_SITES:
            conditions_site(os.path.join(ROOT, "graphene"), motif)
        return
    if batch == "spin":
        spin(os.path.join(ROOT, "graphene"))
        return
    if batch == "spin_relax":
        spin_relax(os.path.join(ROOT, "graphene"))
        return
    if batch == "convergence":
        convergence(os.path.join(ROOT, "graphene"))
        return
    if batch == "escape_end":
        escape_end(os.path.join(ROOT, "graphene"))
        return
    if batch == "points":                    # python dft/make_inputs.py points <file.extxyz> <label> [gamma|331]
        points(os.path.join(ROOT, "graphene"), sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else "331")
        return
    if batch == "neb_points":
        neb_points(os.path.join(ROOT, "graphene"))
        return
    if batch == "conditions":
        conditions(os.path.join(ROOT, "graphene"))
        return
    if batch == "orr":
        orr(os.path.join(ROOT, "graphene"))
        return
    if batch == "graphene3":
        from_xtb(os.path.join(ROOT, "graphene"))
        return
    if batch == "library":
        from_xtb(os.path.join(ROOT, "graphene"), "xtb_selected_library.csv", "xTB library")
        return
    if batch == "anchors":
        from_xtb(os.path.join(ROOT, "graphene"), "xtb_selected_anchors.csv", "xTB calibration anchor")
        return
    if batch == "sample":
        from_xtb(os.path.join(ROOT, "graphene"), "xtb_selected_sample.csv", "xTB random sample")
        return
    if batch == "stability":
        stability(os.path.join(ROOT, "graphene"))
        return
    sub, motifs = BATCHES[batch]
    base = os.path.join(ROOT, sub)
    cell = None
    for motif, why in motifs:
        atoms, info = build(motif)
        cell = atoms.cell
        fixed = [anchor(atoms, info["imetal"])]
        common = {"motif": motif, "enzyme": why, "imetal": info["imetal"], "idonors": info["idonors"],
                  "fixed": fixed}
        write_run(os.path.join(base, dirname(motif), "bare"), atoms, dict(common, state="bare"), fixed)
        for site in h_sites(info, atoms):
            ah = with_h(atoms, info, site)
            write_run(os.path.join(base, dirname(motif), "H_" + site), ah,
                      dict(common, state="H_" + site, ih=len(ah) - 1), fixed)
    h2_reference(base, cell)
    runs = sorted(os.path.relpath(r, base) for r, _, fs in os.walk(base) if "relax.in" in fs)
    print("%d run directories under %s" % (len(runs), base))
    for r in runs:
        if r.split(os.sep)[0] in {dirname(m) for m, _ in motifs}:
            print("  " + r)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "graphene1")
