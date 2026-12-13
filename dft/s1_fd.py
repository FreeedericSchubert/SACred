"""S1 of paper/stability_plan.md: partial-Hessian finite differences of the two Co sites and their empty sites at
PBE-D3, 3x3x1 k (the S0 settings), for the harmonic free energies of the sites.

    python dft/s1_fd.py inputs     # -> runs/graphene/<site>/fd_bare_<n>, runs/graphene/_ref/<site>_fd_<n>,
                                   #    list in dft/stability_s1.txt
    python dft/s1_fd.py analyse    # -> data/stability_s1_checks.csv, data/stability_s1_modes.csv,
                                   #    data/stability_free_energy.csv
    python dft/s1_fd.py selftest   # partial Hessian = bench.hessian_modes when all atoms are displaced (N2, NH3)
    python dft/s1_fd.py fix        # -> runs/graphene/Co-N3C_DV/fd_bare_3 (fixed-moment rerun), dft/stability_s1_fix.txt
    python dft/s1_fd.py conf       # configurational term kT ln(theta/(1-theta)) -> data/stability_s1_conf.csv
    python dft/s1_fd.py shell2_inputs   # second shell of Co-N3C:DV -> fd_shell2_<n>, dft/stability_s1_shell2.txt
    python dft/s1_fd.py shell2_analyse  # -> data/stability_s1_shell2.csv

Displaced atoms: Co and its 4 donors (15 dof) in the Co sites; the same 4 donors (12 dof, same indices: the empty
site is the Co site without its last atom, Co) in the empty sites. Central differences, +-0.01 A (bench.DELTA, as
R0 stage 1b). Central differences cancel the residual force of the S0 geometry (Co-N3C accepted at fmax
1.5e-4 Ry/bohr), so it needs no correction.
Geometries: S0 (Co-N3C: accepted.extxyz; the others: the final geometry of relax.out).
Each run directory: relax.in = SCF at the S0 geometry (the S0 input with calculation 'scf'), disp_<i><axis><p|m>.in
(restart from the density in /dev/shm), post.sh loops over them. The displacements of a structure are split into
chunks of at most 15 (one job each, ~16 SCFs of 11-18 min at 24 cores, 6 h); every chunk repeats the equilibrium
SCF, which also checks that all chunks start from the same spin state.

Analysis: partial Hessian over the displaced atoms (the rest held fixed), symmetrised and mass-weighted;
F_vib(T) = sum over real modes of [e/2 + kT ln(1 - exp(-e/kT))]; dF_vib = F_vib(Co site, 15 modes) - F_vib(empty
site, 12 modes). dG_f(T) = E_f + dF_vib - [mu_Co(T) - E_bulk], E_f = E(Co site) - E(empty site) - E_bulk per Co
(S0 energies, PBE-D3, bulk = S0 hcp Co, runs/bulk/Co_tight), mu_Co(T) - E_bulk = ZPE(hcp, PBE-D3) + JANAF G(T)-H(0)
(dft/mu_co.py, data/mu_co_janaf.csv; JANAF holds the electronic and magnetic F of real Co). Optional: + dF_el(site -
empty) from data/el_fd.csv (700/1000/1300 K). Configurational term kT ln(theta/(1-theta)): `conf`.
Checks: equilibrium SCF of every chunk vs S0 (energy, total magnetization), total magnetization of every
displacement vs its chunk's equilibrium (flag > 0.05 muB: forces from another spin state), imaginary modes, modes
< 10 meV (large -TS, fixed-environment approximation least reliable), Hessian asymmetry.

Fix (2026-12-06): Co-N3C:DV has two close spin states (S0: total -0.62 muB; another at -1.17 muB, +85 meV). The
restart of fd_bare_1 (12-05) started from atomic densities and ended in the wrong one; the displacements restart from
the previous density, so it carried on (BAD). fd_bare_3 reruns the missing displacements: relax.in = equilibrium SCF
with tot_magnetization fixed at |m(S0)| (the spin-flipped image of the S0 state, same energy and forces), eq_free.in
= unconstrained SCF from that density (the chunk's equilibrium; post.sh stops if |m| is off by > 0.05 muB), and every
displacement starts from the eq_free density (not chained) with atomic wavefunctions.
"""
import glob
import json
import math
import os
import re
import sys

import numpy as np
from ase.io import read

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bench import DATA, DELTA, block, final, labels_of, stage1_dir, with_structure, write
from make_inputs import ROOT, TIGHT_SITES, dirname


GRAPHENE = os.path.join(ROOT, "graphene")
CHUNK = 15                                    # displacements per job
RES_FD = "NTASKS=24\nMEM=24G\nHOURS=6\n"      # as S0 (seff 13.5 GB; /dev/shm work files not counted)
# finite differences: every disp_*.in once, restarted from the density in /dev/shm (prefix pw). A job that starts
# after a time-out finds no density there (the job's /dev/shm is cleared), so it reruns the equilibrium SCF first.
POST_FD = """nk=1; grep -q "nspin = 2" relax.in && nk=2
[ -d "$ESPRESSO_TMPDIR/pw.save" ] || mpirun pw.x -nk $nk -in relax.in > eq_rerun.out
for f in disp_*.in; do
    o=${f%.in}.out
    grep -q "convergence has been achieved" "$o" 2>/dev/null && grep -q "JOB DONE" "$o" && continue
    mpirun pw.x -nk $nk -in "$f" > "$o"
done
for f in disp_*.in; do grep -q "convergence has been achieved" "${f%.in}.out" && grep -q "JOB DONE" "${f%.in}.out" || exit 1; done
"""


def structures():
    """(name, run base, S0 dir, atoms, displaced indices) for the two Co sites and their empty sites."""
    out = []
    for motif, ref in TIGHT_SITES.items():
        s0 = os.path.join(GRAPHENE, dirname(motif), "tight_bare")
        acc = os.path.join(s0, "accepted.extxyz")
        atoms = read(acc) if os.path.exists(acc) else final(s0)
        co = atoms.get_chemical_symbols().index("Co")
        assert co == len(atoms) - 1, "Co must be the last atom (empty site = Co site without it)"
        d = atoms.get_distances(co, range(len(atoms)), mic=True)
        donors = [int(i) for i in np.argsort(d)[1:5]]
        assert d[donors[-1]] < 2.2 < d[np.argsort(d)[5]], "4 donors expected within 2.2 A"
        empty_dir = os.path.join(GRAPHENE, "_ref", ref + "_tight")
        empty = final(empty_dir)
        assert empty.get_chemical_symbols() == atoms.get_chemical_symbols()[:-1]
        shift = max(np.linalg.norm(empty.positions[i] - atoms.positions[i]) for i in donors)
        assert shift < 0.3, "donor indices do not match between the Co and the empty site"
        out.append((motif, os.path.join(GRAPHENE, dirname(motif), "fd_bare"), s0, atoms, [co] + donors))
        out.append((ref, os.path.join(GRAPHENE, "_ref", ref + "_fd"), empty_dir, empty, donors))
    return out


def inputs():
    runs = []
    for name, base, s0, atoms, idx in structures():
        template = open(os.path.join(s0, "relax.in")).read()
        labels = labels_of(template)
        # the cell read back from pw.x output is rounded (~1e-7 relative); keep the S0 input cell exactly
        atoms.set_cell([[float(x) for x in l.split()] for l in block(template, "CELL_PARAMETERS angstrom", 3)])
        disps = {}
        for i in idx:
            for a, ax in enumerate("xyz"):
                for sign, tag in ((1, "p"), (-1, "m")):
                    d = atoms.copy()
                    d.positions[i, a] += sign * DELTA
                    disps["disp_%02d%s%s.in" % (i, ax, tag)] = with_structure(template, d, labels, restart=True)
        names = list(disps)
        n = math.ceil(len(names) / CHUNK)
        size = math.ceil(len(names) / n)
        for c in range(n):
            part = names[c * size:(c + 1) * size]
            path = "%s_%d" % (base, c + 1)
            meta = {"system": name, "stage": "S1 finite differences (PBE-D3, 3x3x1 k)",
                    "start": "S0 geometry of " + os.path.relpath(s0, ROOT) +
                             (" (accepted.extxyz)" if os.path.exists(os.path.join(s0, "accepted.extxyz")) else ""),
                    "displaced_atoms": idx, "displaced_labels": [labels[i] for i in idx], "delta_A": DELTA,
                    "chunk": "%d/%d" % (c + 1, n), "displacements": part}
            if write(path, with_structure(template, atoms, labels), meta, resources=RES_FD, post=POST_FD,
                     files={k: disps[k] for k in part}):
                print("written", os.path.relpath(path, ROOT), len(part), "displacements")
            else:
                print("exists, kept", os.path.relpath(path, ROOT))
            runs.append(path)
    rel = [os.path.relpath(r, os.path.dirname(ROOT)) for r in runs]
    open(os.path.join(os.path.dirname(ROOT), "stability_s1.txt"), "w").write("\n".join(rel) + "\n")
    print("S1: %d run directories (dft/stability_s1.txt)" % len(rel))


FIX = ("Co-N3C:DV", "fd_bare_1", "fd_bare_3")  # site, run with the wrong-state displacements, new run
# fixed-moment equilibrium, then the unconstrained one from its density; every displacement from the eq_free density
POST_FIX = """nk=1; grep -q "nspin = 2" relax.in && nk=2
S=$ESPRESSO_TMPDIR
if [ ! -d "$S/eq_rho" ]; then
    [ -d "$S/pw.save" ] || mpirun pw.x -nk $nk -in relax.in > eq_rerun.out
    mpirun pw.x -nk $nk -in eq_free.in > eq_free.out
    grep -q "convergence has been achieved" eq_free.out || exit 1
    m=$(grep "total magnetization" eq_free.out | tail -1 | awk '{print $4}')
    awk -v m="$m" -v t="%(m)s" 'BEGIN { a = m < 0 ? -m : m; exit !(a > t - 0.05 && a < t + 0.05) }' \\
        || { echo "eq_free: total magnetization $m, not the S0 state (|m| %(m)s)"; exit 1; }
    mkdir -p "$S/eq_rho.tmp" && cp "$S"/pw.save/charge-density.* "$S/eq_rho.tmp/" && mv "$S/eq_rho.tmp" "$S/eq_rho"
fi
for f in disp_*.in; do
    o=${f%%.in}.out
    grep -q "convergence has been achieved" "$o" 2>/dev/null && grep -q "JOB DONE" "$o" && continue
    cp "$S"/eq_rho/* "$S/pw.save/"
    mpirun pw.x -nk $nk -in "$f" > "$o"
done
for f in disp_*.in; do grep -q "convergence has been achieved" "${f%%.in}.out" && grep -q "JOB DONE" "${f%%.in}.out" || exit 1; done
"""
RES_FIX = "NTASKS=24\nMEM=24G\nHOURS=12\n"     # fixed-moment SCF from atoms (first job: 293 iterations, 4 h) + 11 x ~30 min


def fix():
    """fd_bare_3: the displacements of fd_bare_1 without a usable output, with the fixed-moment start (see docstring)."""
    site, src, new = FIX
    name, base, s0, atoms, idx = [s for s in structures() if s[0] == site][0]
    path_src, path = base[:-len("fd_bare")] + src, base[:-len("fd_bare")] + new
    fo, _ = disp_forces(path_src)
    done = {"disp_%02d%s%s.in" % (k[0], "xyz"[k[1]], "p" if k[2] > 0 else "m") for k in fo}
    todo = [n for n in json.load(open(os.path.join(path_src, "meta.json")))["displacements"] if n not in done]
    eq = os.path.join(path_src, "relax.out.1")                   # the first job's equilibrium = S0 state
    assert converged(open(eq).read()) and abs(final(path_src, "relax.out.1").get_potential_energy() - atoms.get_potential_energy()) < 1e-3
    m = abs(total_mag(open(eq).read()))
    template = open(os.path.join(s0, "relax.in")).read()
    labels = labels_of(template)
    atoms.set_cell([[float(x) for x in l.split()] for l in block(template, "CELL_PARAMETERS angstrom", 3)])
    assert "nspin = 2\n" in template and "tot_magnetization" not in template
    fixed = with_structure(template, atoms, labels).replace("nspin = 2\n", "nspin = 2\n  tot_magnetization = %.2f\n" % m)
    free = with_structure(template, atoms, labels).replace("&ELECTRONS\n", "&ELECTRONS\n  startingpot = 'file'\n")
    files = {"eq_free.in": free}
    for n in todo:
        g = re.match(r"disp_(\d+)([xyz])([pm])\.in$", n)
        d = atoms.copy()
        d.positions[int(g.group(1)), "xyz".index(g.group(2))] += DELTA if g.group(3) == "p" else -DELTA
        files[n] = with_structure(template, d, labels).replace("&ELECTRONS\n", "&ELECTRONS\n  startingpot = 'file'\n")
    meta = {"system": name, "stage": "S1 finite differences (PBE-D3, 3x3x1 k), fixed-moment rerun of " + src,
            "start": "S0 geometry of " + os.path.relpath(s0, ROOT) + " (accepted.extxyz); relax.in tot_magnetization "
                     "%.2f (|m| of %s/relax.out.1), eq_free.in unconstrained from that density" % (m, src),
            "displaced_atoms": idx, "displaced_labels": [labels[i] for i in idx], "delta_A": DELTA,
            "chunk": "rerun of %s" % src, "displacements": todo}
    if write(path, fixed, meta, resources=RES_FIX, post=POST_FIX % {"m": "%.2f" % m}, files=files):
        print("written", os.path.relpath(path, ROOT), len(todo), "displacements:", " ".join(t[5:-3] for t in todo))
    else:
        print("exists, kept", os.path.relpath(path, ROOT))
    rel = os.path.relpath(path, os.path.dirname(ROOT))
    open(os.path.join(os.path.dirname(ROOT), "stability_s1_fix.txt"), "w").write(rel + "\n")


KB = 8.617333262e-5                           # eV/K
MAG_TOL = 0.05                                # muB, displacement vs equilibrium
SOFT = 0.010                                  # eV (81 cm-1)
CM1 = 8065.54                                 # cm-1 per eV


# outputs not used, by run directory (relative to runs/); the files stay in the run directory
BAD = {"graphene/Co-N3C_DV/fd_bare_1": {
    "relax.out": "restart 12-05 from atomic densities: other spin state (-1.17 muB, +85 meV vs S0); "
                 "the first job's equilibrium is relax.out.1",
    "disp_41xp.out": "started from that density: -1.10 muB",
    "disp_41ym.out": "same state, unconverged; job 26964653 cancelled 12-06"}}
EQ_OUTS = ("eq_free.out", "relax.out", "relax.out.1", "eq_rerun.out")   # the first usable one is the chunk's equilibrium


def fixed_moment(text):
    """pw.x output of a tot_magnetization run (two Fermi energies)."""
    return "Fermi energies are" in text


def converged(text):
    return "convergence has been achieved" in text and "JOB DONE" in text


def total_mag(text):
    m = re.findall(r"total magnetization\s+=\s+(-?\d+\.\d+)", text)
    return float(m[-1]) if m else 0.0


def disp_forces(path):
    """{(atom, axis, sign): forces (N, 3) in eV/A} and {key: total magnetization} of the finished disp_*.out in a run
    directory; missing, unconverged and BAD outputs are left out."""
    forces, mags = {}, {}
    bad = BAD.get(os.path.relpath(path, ROOT), {})
    for f in sorted(glob.glob(os.path.join(path, "disp_*.out"))):
        if os.path.basename(f) in bad:
            continue
        m = re.match(r"disp_(\d+)([xyz])([pm])\.out$", os.path.basename(f))
        text = open(f).read()
        if m and converged(text):
            key = (int(m.group(1)), "xyz".index(m.group(2)), 1 if m.group(3) == "p" else -1)
            forces[key] = final(path, os.path.basename(f)).get_forces()
            mags[key] = total_mag(text)
    return forces, mags


def partial_modes(atoms, idx, forces):
    """Harmonic energies (eV, imaginary as negative) of the partial Hessian over the atoms idx, all others held fixed,
    and the largest asymmetry |H - H^T| (eV/A^2). With idx = all atoms this is bench.hessian_modes."""
    from ase import units
    n = len(idx)
    cols = np.ravel([[3 * j + b for b in range(3)] for j in idx])
    H = np.zeros((3 * n, 3 * n))
    for k, i in enumerate(idx):
        for a in range(3):
            H[3 * k + a] = -(forces[(i, a, 1)] - forces[(i, a, -1)]).ravel()[cols] / (2 * DELTA)
    asym = float(np.abs(H - H.T).max())
    H = (H + H.T) / 2
    m = np.repeat(atoms.get_masses()[idx], 3)
    w2 = np.linalg.eigvalsh(H / np.sqrt(np.outer(m, m)))
    s = units._hbar * 1e10 / np.sqrt(units._e * units._amu)
    return np.sort(s * np.sign(w2) * np.sqrt(np.abs(w2))), asym


def f_vib(e, T):
    """Harmonic Helmholtz energy (eV) of the real modes e (eV), ZPE included."""
    e = e[e > 0]
    if T <= 0:
        return 0.5 * e.sum()
    return 0.5 * e.sum() + KB * T * np.log1p(-np.exp(-e / (KB * T))).sum()


def selftest():
    from bench import BENCH, GAS, hessian_modes
    for mol in ("N2", "NH3"):
        path = os.path.join(BENCH, mol, "vib_pbe_d3")
        eq = final(path)
        forces, _ = disp_forces(path)
        ref = hessian_modes(eq, forces)
        new, asym = partial_modes(eq, list(range(len(eq))), forces)
        nvib = 3 * len(eq) - (5 if GAS[mol][0] == "linear" else 6)
        print("%s: max |partial - hessian_modes| = %.2e eV, asym %.3f eV/A^2, modes (cm-1): %s" % (
            mol, np.abs(new - ref).max(), asym, " ".join("%.0f" % (x * CM1) for x in new[-nvib:])))
        assert np.abs(new - ref).max() < 1e-12


def analyse():
    """Modes, checks and dG_f(T) of the S1 runs found locally (after dft/sync.sh pull); sites with missing
    displacements get no free energy."""
    import pandas as pd
    checks, modes, fvib, s0e = [], [], {}, {}
    for name, base, s0, atoms, idx in structures():
        s0e[name] = atoms.get_potential_energy()
        forces, mags = {}, {}
        for path in sorted(glob.glob(base + "_[0-9]*")):
            meta = json.load(open(os.path.join(path, "meta.json")))
            eq_e, eq_m = np.nan, np.nan
            bad = BAD.get(os.path.relpath(path, ROOT), {})
            for out in EQ_OUTS:
                f = os.path.join(path, out)
                if os.path.exists(f) and converged(open(f).read()):
                    text = open(f).read()
                    e = final(path, out).get_potential_energy()   # ASE units as the S0 energies (Ry of CODATA 2006)
                    checks.append({"system": name, "run": os.path.relpath(path, ROOT), "output": out,
                                   "E_eV": e, "dE_vs_S0_meV": 1000 * (e - s0e[name]), "mag_muB": total_mag(text),
                                   "flag": "not used: " + bad[out] if out in bad else
                                           "fixed moment" if fixed_moment(text) else ""})
                    if out not in bad and out != "eq_rerun.out" and np.isnan(eq_e) and not fixed_moment(text):
                        eq_e, eq_m = e, total_mag(text)
            fo, ma = disp_forces(path)
            want = [n[:-3] for n in meta["displacements"]]
            done = [k for k in fo if "disp_%02d%s%s" % (k[0], "xyz"[k[1]], "p" if k[2] > 0 else "m") in want]
            dm = max([abs(ma[k] - eq_m) for k in done], default=np.nan)
            checks.append({"system": name, "run": os.path.relpath(path, ROOT), "output": "disp_*.out",
                           "n_done": len(done), "n_total": len(want), "max_dmag_vs_eq_muB": dm,
                           "flag": "spin changed" if dm > MAG_TOL else ""})
            forces.update({k: fo[k] for k in done})
            mags.update({k: ma[k] for k in done})
        need = [(i, a, s) for i in idx for a in range(3) for s in (1, -1)]
        missing = [k for k in need if k not in forces]
        if missing:
            print("%-26s %d of %d displacements missing: no modes" % (name, len(missing), len(need)))
            continue
        e, asym = partial_modes(atoms, idx, forces)
        fvib[name] = e
        flags = ["imaginary" if x < 0 else "soft" if x < SOFT else "" for x in e]
        modes += [{"system": name, "mode": k + 1, "E_meV": 1000 * x, "nu_cm1": x * CM1, "flag": f}
                  for k, (x, f) in enumerate(zip(e, flags))]
        print("%-26s %d modes %.0f-%.0f cm-1, %d imaginary, %d < %.0f cm-1, asym %.3f eV/A^2, ZPE %.3f eV" % (
            name, len(e), e[0] * CM1, e[-1] * CM1, sum(x < 0 for x in e), sum(0 <= x < SOFT for x in e),
            SOFT * CM1, asym, f_vib(e, 0)))
    pd.DataFrame(checks).to_csv(os.path.join(DATA, "stability_s1_checks.csv"), index=False, float_format="%.6f")
    pd.DataFrame(modes, columns=["system", "mode", "E_meV", "nu_cm1", "flag"]).to_csv(
        os.path.join(DATA, "stability_s1_modes.csv"), index=False, float_format="%.4f")

    bulk = final(stage1_dir("Co_hcp", "pbe_d3"))
    e_bulk = bulk.get_potential_energy() / len(bulk)
    mu = pd.read_csv(os.path.join(DATA, "mu_co_janaf.csv")).set_index("T_K")["mu_minus_E_static_eV"]
    el = pd.read_csv(os.path.join(DATA, "el_fd.csv"))
    rows = []
    for motif, ref in TIGHT_SITES.items():
        e_f = s0e[motif] - s0e[ref] - e_bulk
        for T, dmu in mu.items():
            dfv = f_vib(fvib[motif], T) - f_vib(fvib[ref], T) if motif in fvib and ref in fvib else np.nan
            r = el[(el.system == "dF_el %s - empty" % dirname(motif)) & np.isclose(el.T_K, T)]   # el_fd names sites by run dir
            dfe = float(r.F_el_eV.iloc[0]) if len(r) else np.nan
            rows.append({"site": motif, "T_K": T, "E_f_eV": e_f, "dF_vib_eV": dfv, "mu_Co_minus_E_bulk_eV": dmu,
                         "dG_f_eV": e_f + dfv - dmu, "dF_el_eV": dfe, "dG_f_with_el_eV": e_f + dfv - dmu + dfe})
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(DATA, "stability_free_energy.csv"), index=False, float_format="%.5f")
    print("E_f (S0, PBE-D3, vs hcp Co):", ", ".join("%s %.3f eV" % (m, s0e[m] - s0e[r] - e_bulk)
                                                    for m, r in TIGHT_SITES.items()))
    sel = df[df.T_K.isin([0, 1073.15, 1100, 1300])] if df.dF_vib_eV.notna().any() else df.iloc[0:0]
    if len(sel):
        print(sel.to_string(index=False, float_format="%.3f"))
    print("written data/stability_s1_checks.csv, stability_s1_modes.csv, stability_free_energy.csv")


# ------------------------------------------------------------------------------------ configurational term (12-08)
THETAS = (0.5, 0.9, 0.99, 0.999)              # Co occupancy of the available sites


def conf():
    """Configurational term of dilute sites (lattice gas of Co over N_s equivalent sites, exchange with bulk Co at
    mu_Co(T); stability_plan.md S1). At occupancy theta, Co in a site has mu = mu_Co(T) + dG_f + kT ln(theta/(1-theta)),
    so it stays while dG_conf = dG_f + kT ln(theta/(1-theta)) < 0; equilibrium theta_eq = 1/(1 + exp(dG_f/kT)).
    dG_f with dF_el where data/el_fd.csv has it. No orientational factor: Co lies in the donor plane in both S0 sites
    (|dz| < 0.05 A, column Co_dz_A), so there is no up/down pair. -> data/stability_s1_conf.csv"""
    import pandas as pd
    dz = {}
    for name, base, s0, atoms, idx in structures():
        if "Co" in atoms.get_chemical_symbols():
            z = atoms.positions[:, 2]
            dz[name] = float(z[idx[0]] - np.mean(z[idx[1:]]))
            assert abs(dz[name]) < 0.05, (name, dz[name])
    df = pd.read_csv(os.path.join(DATA, "stability_free_energy.csv"))
    rows = []
    for r in df[df.T_K > 0].itertuples():
        el = not np.isnan(r.dG_f_with_el_eV)
        g = r.dG_f_with_el_eV if el else r.dG_f_eV
        kt = KB * r.T_K
        row = {"site": r.site, "T_K": r.T_K, "dG_f_eV": g, "with_dF_el": el, "Co_dz_A": dz[r.site], "kT_eV": kt,
               "theta_eq": 1 / (1 + np.exp(g / kt)), "log10_vacant_eq": (g / kt - np.logaddexp(0, g / kt)) / np.log(10)}
        for th in THETAS:
            row["dG_conf_theta%g_eV" % th] = g + kt * np.log(th / (1 - th))
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(DATA, "stability_s1_conf.csv"), index=False, float_format="%.6g")
    sel = out[np.isclose(out.T_K, 1073.15) | out.T_K.isin([1000, 1300])]
    print(sel.drop(columns=["Co_dz_A", "kT_eV", "theta_eq"]).to_string(index=False, float_format="%.3f"))
    print("written data/stability_s1_conf.csv")


# ----------------------------------------------------------------------- second-shell check on Co-N3C:DV (12-08)
# stability_plan.md S1: add the C neighbours of the donors (8 C, 24 dof, 48 SCFs per structure) to the displaced set of
# Co-N3C:DV and its empty site; accept the first-shell dF_vib if it changes by < 0.05 eV at 1000 C (SHELL2_TOL).
# The first-shell runs already hold the forces on the second shell (cross terms); only the new rows are computed.
SHELL2 = "Co-N3C:DV"
SHELL2_TOL = 0.05                             # eV at 1273.15 K
SHELL2_CHUNKS = {"co": 4, "empty": 3}         # 12 / 16 displacements per job
RES_SHELL2 = {"co": "NTASKS=24\nMEM=24G\nHOURS=10\n",     # fd_bare_3: fixed-moment eq 47 min, eq_free 14 min,
              "empty": "NTASKS=24\nMEM=24G\nHOURS=8\n"}   # displacements 17-28 min; empty site eq 27 min, 14-19 min


def shell2_of(atoms, idx):
    """C neighbours (< 1.7 A) of the donors that S1 did not displace."""
    donors = [i for i in idx if atoms[i].symbol != "Co"]
    d = atoms.get_all_distances(mic=True)
    return sorted({int(j) for i in donors for j in np.where((d[i] > 0.1) & (d[i] < 1.7))[0]
                   if j not in idx and atoms[j].symbol == "C"})


def shell2_structures():
    """(name, base of the S1 runs, base of the new runs, S0 dir, atoms, first-shell idx, second-shell idx) of SHELL2
    and its empty site (same indices in both)."""
    out = []
    for name, base, s0, atoms, idx in structures():
        if name in (SHELL2, TIGHT_SITES[SHELL2]):
            sbase = base[:-len("fd_bare")] + "fd_shell2" if name == SHELL2 else base + "_shell2"
            out.append((name, base, sbase, s0, atoms, idx, shell2_of(atoms, idx)))
    assert len(out) == 2 and out[0][6] == out[1][6] and len(out[0][6]) == 8, [o[6] for o in out]
    return out


def shell2_inputs():
    """-> runs/graphene/Co-N3C_DV/fd_shell2_<n> (fixed-moment start as fd_bare_3, POST_FIX) and
    runs/graphene/_ref/site_N3C_DV_fd_shell2_<n> (chained restarts as the S1 chunks, POST_FD); dft/stability_s1_shell2.txt"""
    runs = []
    start = "&ELECTRONS\n  startingpot = 'file'\n"
    for name, base, sbase, s0, atoms, idx, sh in shell2_structures():
        co = name == SHELL2
        template = open(os.path.join(s0, "relax.in")).read()
        labels = labels_of(template)
        atoms.set_cell([[float(x) for x in l.split()] for l in block(template, "CELL_PARAMETERS angstrom", 3)])
        if co:
            m = abs(total_mag(open(base + "_3/eq_free.out").read()))      # the S0 state (0.62 muB)
            assert "nspin = 2\n" in template and "tot_magnetization" not in template
            eq = with_structure(template, atoms, labels).replace("nspin = 2\n", "nspin = 2\n  tot_magnetization = %.2f\n" % m)
            common = {"eq_free.in": with_structure(template, atoms, labels).replace("&ELECTRONS\n", start)}
            post, note = POST_FIX % {"m": "%.2f" % m}, "; relax.in tot_magnetization %.2f, eq_free.in free from it" % m
        else:
            eq, common, post, note = with_structure(template, atoms, labels), {}, POST_FD, ""
        disps = {}
        for i in sh:
            for a, ax in enumerate("xyz"):
                for sign, tag in ((1, "p"), (-1, "m")):
                    d = atoms.copy()
                    d.positions[i, a] += sign * DELTA
                    disps["disp_%02d%s%s.in" % (i, ax, tag)] = (with_structure(template, d, labels).replace(
                        "&ELECTRONS\n", start) if co else with_structure(template, d, labels, restart=True))
        names, n = list(disps), SHELL2_CHUNKS["co" if co else "empty"]
        size = math.ceil(len(names) / n)
        for c in range(n):
            part, path = names[c * size:(c + 1) * size], "%s_%d" % (sbase, c + 1)
            meta = {"system": name, "stage": "S1 second-shell check (PBE-D3, 3x3x1 k)",
                    "start": "S0 geometry of " + os.path.relpath(s0, ROOT) + note,
                    "displaced_atoms": sh, "displaced_labels": [labels[i] for i in sh], "first_shell": idx,
                    "delta_A": DELTA, "chunk": "%d/%d" % (c + 1, n), "displacements": part}
            if write(path, eq, meta, resources=RES_SHELL2["co" if co else "empty"], post=post,
                     files=dict(common, **{k: disps[k] for k in part})):
                print("written", os.path.relpath(path, ROOT), len(part), "displacements")
            else:
                print("exists, kept", os.path.relpath(path, ROOT))
            runs.append(path)
    rel = [os.path.relpath(r, os.path.dirname(ROOT)) for r in runs]
    open(os.path.join(os.path.dirname(ROOT), "stability_s1_shell2.txt"), "w").write("\n".join(rel) + "\n")
    print("S1 second shell: %d run directories (dft/stability_s1_shell2.txt)" % len(rel))


def eq_mag(path):
    """Total magnetization of a chunk's equilibrium SCF (first usable unconstrained one of EQ_OUTS)."""
    bad = BAD.get(os.path.relpath(path, ROOT), {})
    for out in EQ_OUTS:
        f = os.path.join(path, out)
        if out not in bad and out != "eq_rerun.out" and os.path.exists(f):
            t = open(f).read()
            if converged(t) and not fixed_moment(t):
                return total_mag(t)
    return np.nan


def shell2_analyse():
    """dF_vib(T) of Co-N3C:DV from the first shell (S1) and from first + second shell -> data/stability_s1_shell2.csv.
    Spin check: |m| of every displacement vs its chunk's equilibrium (flag > MAG_TOL: forces from another state)."""
    import pandas as pd
    e1, e2 = {}, {}
    for name, base, sbase, s0, atoms, idx, sh in shell2_structures():
        forces = {}
        for path in sorted(glob.glob(base + "_[0-9]*")) + sorted(glob.glob(sbase + "_[0-9]*")):
            fo, ma = disp_forces(path)
            m0 = eq_mag(path)
            flip = [k for k in fo if abs(abs(ma[k]) - abs(m0)) > MAG_TOL]
            if flip:
                print("%s: %d displacements in another spin state (|m| vs %.2f), not used" % (
                    os.path.relpath(path, ROOT), len(flip), m0))
            forces.update({k: v for k, v in fo.items() if k not in flip})
        need = lambda at: [(i, a, s) for i in at for a in range(3) for s in (1, -1)]
        if all(k in forces for k in need(idx)):
            e1[name] = partial_modes(atoms, idx, forces)[0]
        miss = [k for k in need(idx + sh) if k not in forces]
        if miss:
            print("%-22s second shell: %d of %d displacements missing" % (name, len(miss), len(need(sh))))
            continue
        e2[name], asym = partial_modes(atoms, idx + sh, forces)
        print("%-22s %d modes, %d imaginary, asym %.3f eV/A^2, ZPE %.3f eV (first shell %.3f)" % (
            name, len(e2[name]), sum(e2[name] < 0), asym, f_vib(e2[name], 0), f_vib(e1[name], 0)))
    ref = TIGHT_SITES[SHELL2]
    if not all(k in d for d in (e1, e2) for k in (SHELL2, ref)):
        print("first shell (S1) ZPE:", {k: round(f_vib(v, 0), 3) for k, v in e1.items()})
        return
    rows = []
    for T in (0, 298.15, 700, 1000, 1073.15, 1273.15, 1300):
        d1 = f_vib(e1[SHELL2], T) - f_vib(e1[ref], T)
        d2 = f_vib(e2[SHELL2], T) - f_vib(e2[ref], T)
        rows.append({"T_K": T, "dF_vib_first_shell_eV": d1, "dF_vib_two_shells_eV": d2, "change_eV": d2 - d1})
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(DATA, "stability_s1_shell2.csv"), index=False, float_format="%.5f")
    print(df.to_string(index=False, float_format="%.4f"))
    ch = float(df[np.isclose(df.T_K, 1273.15)].change_eV.iloc[0])
    print("change at 1000 C: %+.3f eV -> %s (tolerance %.2f eV)" % (
        ch, "first shell accepted" if abs(ch) < SHELL2_TOL else "NOT accepted", SHELL2_TOL))
    print("written data/stability_s1_shell2.csv")


if __name__ == "__main__":
    {"inputs": inputs, "analyse": analyse, "selftest": selftest, "fix": fix, "conf": conf,
     "shell2_inputs": shell2_inputs, "shell2_analyse": shell2_analyse}[sys.argv[1] if len(sys.argv) > 1 else "inputs"]()
