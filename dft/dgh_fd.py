"""Harmonic free energy of adsorbed H for dG_H (paper/dgh_harmonic_plan.md, approved 2026-12-10), replacing the
fixed +0.24 eV of Norskov et al. 2005 as in Vijay et al., ACS Catal. 2020 (SI Note 15: harmonic adsorbate, ideal-gas
H2, ASE thermochemistry; Table S2: 3 modes for H*, i.e. only the adsorbate displaced).

    python dft/dgh_fd.py inputs     # -> runs/dgh_fd/<motif dir>_<H state>, list in dft/dgh_fd.txt
                                    #    + runs/dgh_fd/k331_Co-N3C_DV_H_M (3x3x1 check), dft/dgh_fd_k331.txt
    python dft/dgh_fd.py fix        # spin-fixed reruns runs/dgh_fd/<run>_tm, list dft/dgh_fd_tm.txt (12-10)
    python dft/dgh_fd.py analyse    # -> data/dgh_fvib.csv (per FD run), data/dgh_corr.csv (one corr per H state)
    python dft/dgh_fd.py tilt       # Ni-O4 H_M re-relaxation from H shifted along its imaginary mode (12-10)
    python dft/dgh_fd.py selftest   # H-only partial Hessian of H2 vs its full Hessian (R0 vib_pbe_d3)

Definition: dG_H(T) = dE_H + F_vib(H*, T) - 1/2 G_corr(H2, T, 1 bar), T = 298.15 K.
  F_vib(H*) = sum over the 3 H modes [e/2 + kT ln(1 - exp(-e/kT))] (s1_fd.f_vib = ASE HarmonicThermo Helmholtz);
  the site is held fixed and the change of its own modes is neglected (as Vijay).
  G_corr(H2) = G - E_pot of ASE IdealGasThermo (linear, sigma 2, spin 0) with the R0 PBE-D3 H2 frequency and geometry
  (bench.gas('H2', 'pbe_d3'); ZPE 0.271 eV).
Runs: one directory per H state, outside runs/graphene (analyse.py and points.py glob that tree). Geometry = the
positions of the H state's scf.in (the relaxed Gamma geometry); settings = that scf.in (the dG_H setup: GBRV 40/200 Ry,
PBE-D3, dipole correction) at Gamma (K_POINTS gamma, as the relaxation; the geometry is a minimum there), conv_thr
1e-8 Ry, scf_must_converge true. relax.in = equilibrium SCF; disp_<i><axis><p|m>.in = H moved by +-0.01 A
(bench.DELTA), each restarted from the equilibrium density (copied back before every displacement, not chained).
post.sh stops when the equilibrium SCF is not converged and reports a displacement whose |m| differs by > 0.05 muB
from the equilibrium (forces from another spin state; analyse flags it).
Checks (analyse): equilibrium |m| vs the Gamma relaxation's last |m| (> 0.05 muB: other state), imaginary H mode (the
structure is not a minimum at Gamma), modes < 100 cm-1 (largest -TS, least reliable), Hessian asymmetry.
"""
import glob
import json
import os
import re
import sys

import numpy as np
import pandas as pd
from ase import Atoms

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bench import DATA, DELTA, block, labels_of, place, write
from make_inputs import ROOT
from s1_fd import CM1, converged, disp_forces, f_vib, partial_modes, total_mag

GRAPHENE = os.path.join(ROOT, "graphene")
FD = os.path.join(ROOT, "dgh_fd")
LIST = os.path.join(os.path.dirname(ROOT), "dgh_fd.txt")
LIST_K = os.path.join(os.path.dirname(ROOT), "dgh_fd_k331.txt")
LIST_TM = os.path.join(os.path.dirname(ROOT), "dgh_fd_tm.txt")
TM = "_tm"            # suffix of the spin-fixed reruns (fix)
K_CHECK = ("Co-N3C_DV", "H_M")
T0 = 298.15
SOFT = 100.0          # cm-1
RES = "NTASKS=16\nMEM=12G\nHOURS=2\n"         # 7 Gamma SCFs of ~3 min at 16 cores
RES_K = "NTASKS=24\nMEM=24G\nHOURS=4\n"       # 7 SCFs at 3x3x1 (~20 min each at 24 cores)
POST = """nk=1; grep -q "nspin = 2" relax.in && nk=2
S=$ESPRESSO_TMPDIR
grep -q "convergence has been achieved" relax.out || { echo "equilibrium SCF not converged"; exit 1; }
m0=$(grep "total magnetization" relax.out | tail -1 | awk '{print $4}')
mkdir -p "$S/eq_save" && cp "$S"/pw.save/* "$S/eq_save/"
for f in disp_*.in; do
    o=${f%.in}.out
    grep -q "convergence has been achieved" "$o" 2>/dev/null && grep -q "JOB DONE" "$o" && continue
    cp "$S"/eq_save/* "$S/pw.save/"
    mpirun pw.x -nk $nk -in "$f" > "$o"
    m=$(grep "total magnetization" "$o" | tail -1 | awk '{print $4}')
    [ -n "$m0" ] && awk -v a="$m" -v b="$m0" 'BEGIN { d = a - b; exit !(d > 0.05 || d < -0.05) }' \\
        && echo "$f: total magnetization $m vs equilibrium $m0"
done
for f in disp_*.in; do grep -q "convergence has been achieved" "${f%.in}.out" && grep -q "JOB DONE" "${f%.in}.out" || exit 1; done
"""


def sites():
    """(name, H run dir, meta) of every graphene H state with a converged scf.out (the rows with a dG_H)."""
    out = []
    for motif_dir in sorted(glob.glob(os.path.join(GRAPHENE, "*"))):
        if os.path.basename(motif_dir).startswith("_"):
            continue
        for hrun in sorted(glob.glob(os.path.join(motif_dir, "H_*"))):
            scf = os.path.join(hrun, "scf.out")
            if not (os.path.exists(scf) and converged(open(scf).read())):
                continue
            out.append(("%s_%s" % (os.path.basename(motif_dir), os.path.basename(hrun)), hrun,
                        json.load(open(os.path.join(hrun, "meta.json")))))
    return out


def structure(text):
    """Atoms (cell, positions) of a pw.x input in angstrom."""
    nat = int(re.search(r"nat = (\d+)", text).group(1))
    cell = [[float(x) for x in l.split()[:3]] for l in block(text, "CELL_PARAMETERS angstrom", 3)]
    lines = block(text, "ATOMIC_POSITIONS angstrom", nat)
    pos = [[float(x) for x in l.split()[1:4]] for l in lines]
    sym = [re.sub(r"\d+$", "", l.split()[0]) for l in lines]
    return Atoms(sym, positions=pos, cell=cell, pbc=True)


def fd_input(text, kpts):
    """The H state's scf.in as the FD SCF: Gamma (or the given k mesh), tighter SCF, no if_pos flags needed."""
    text = text.replace("scf_must_converge = .false.", "scf_must_converge = .true.")
    text = re.sub(r"(?m)^(\s*)conv_thr = \S+", r"\g<1>conv_thr = 1.0d-8", text)
    if kpts is None:
        text = re.sub(r"K_POINTS automatic\n.*\n", "K_POINTS gamma\n", text)
    assert ("K_POINTS gamma" in text) == (kpts is None)
    return text


def fix_spin(text, m_tot, m_abs):
    """Hold the Gamma relaxation's spin state: nspin 1 when it is non-magnetic (|m| < 0.05 muB), else the total
    moment fixed at its m_tot (tot_magnetization; the starting moments stay)."""
    assert "nspin = 2" in text
    if m_abs < 0.05:
        text = text.replace("nspin = 2", "nspin = 1")
        return re.sub(r"(?m)^\s*starting_magnetization\(\d+\) = \S+\n", "", text)
    return text.replace("nspin = 2\n", "nspin = 2\n  tot_magnetization = %.2f\n" % m_tot)


def write_site(name, hrun, meta, path, kpts, resources, spin=None):
    template = fd_input(open(os.path.join(hrun, "scf.in")).read(), kpts)
    if spin:
        template = fix_spin(template, *spin)
    labels = labels_of(template)
    atoms = structure(template)
    ih = meta["ih"]
    assert atoms[ih].symbol == "H", "%s: atom %d is %s, not H" % (name, ih, atoms[ih].symbol)
    eq = place(template, atoms, labels)
    disps = {}
    for a, ax in enumerate("xyz"):
        for sign, tag in ((1, "p"), (-1, "m")):
            d = atoms.copy()
            d.positions[ih, a] += sign * DELTA
            t = place(template, d, labels)
            t = re.sub(r"max_seconds = \d+", "max_seconds = 1800", t)
            t = t.replace("&ELECTRONS\n", "&ELECTRONS\n  startingwfc = 'file'\n  startingpot = 'file'\n")
            disps["disp_%02d%s%s.in" % (ih, ax, tag)] = t
    meta_fd = {"system": meta["motif"], "state": meta["state"], "stage": "harmonic dG_H (H-only finite differences)",
               "start": "positions of " + os.path.relpath(os.path.join(hrun, "scf.in"), ROOT),
               "k": "gamma" if kpts is None else "%dx%dx%d" % kpts, "ih": ih, "delta_A": DELTA,
               "displacements": sorted(disps)}
    if spin:
        meta_fd["spin"] = ("nspin 1 (Gamma relaxation non-magnetic)" if spin[1] < 0.05 else
                           "tot_magnetization %.2f (Gamma relaxation)" % spin[0])
    ok = write(path, eq, meta_fd, resources=resources, post=POST, files=disps)
    print(("written " if ok else "exists, kept ") + os.path.relpath(path, ROOT))
    return path


def inputs():
    runs = [write_site(n, h, m, os.path.join(FD, n), None, RES) for n, h, m in sites()]
    rel = [os.path.relpath(r, os.path.dirname(ROOT)) for r in runs]
    open(LIST, "w").write("\n".join(rel) + "\n")
    n, h, m = [s for s in sites() if s[0] == "%s_%s" % K_CHECK][0]
    k = write_site(n, h, m, os.path.join(FD, "k331_" + n), (3, 3, 1), RES_K)
    open(LIST_K, "w").write(os.path.relpath(k, os.path.dirname(ROOT)) + "\n")
    print("dG_H FD: %d run directories (dft/dgh_fd.txt) + k check (dft/dgh_fd_k331.txt)" % len(rel))


def relax_mags(hrun):
    """(m_tot, |m|) of the Gamma relaxation's last SCF."""
    text = open(os.path.join(hrun, "relax.out")).read()
    t = re.findall(r"total magnetization\s+=\s+(-?\d+\.\d+)", text)
    a = re.findall(r"absolute magnetization\s+=\s+(-?\d+\.\d+)", text)
    return (float(t[-1]), float(a[-1])) if t else (0.0, 0.0)


def fix():
    """Reruns (12-10) of the runs whose Gamma equilibrium SCF left the Gamma relaxation's spin state
    (data/dgh_fd_mag_check.csv, eq_vs_gamma_relax: ||m_tot| - |m_tot'|| > 0.1 or ||m| - |m|'| > 0.3 muB; a global spin
    flip counts as the same state). New dirs <run>_tm (pushes skip existing files), list dft/dgh_fd_tm.txt."""
    import pandas as pd
    chk = pd.read_csv(os.path.join(DATA, "dgh_fd_mag_check.csv"))
    bad = set(chk.loc[chk.eq_vs_gamma_relax == True, "dir"])
    runs = []
    for n, h, m in sites():
        if n in bad:
            runs.append(write_site(n, h, m, os.path.join(FD, n + TM), None, RES, spin=relax_mags(h)))
    assert len(runs) == len(bad), sorted(bad - {os.path.basename(r)[:-len(TM)] for r in runs})
    open(LIST_TM, "w").write("\n".join(os.path.relpath(r, os.path.dirname(ROOT)) for r in runs) + "\n")
    print("dG_H FD spin-fixed reruns: %d (dft/dgh_fd_tm.txt)" % len(runs))


def tilt(motif="Ni-O4_DV", state="H_M", shift=0.3):
    """H on top of the metal is a Gamma saddle for Ni-O4 (two imaginary in-plane H modes, forces ~4e-4 Ry/bohr):
    new state <state>t, a relaxation of the same setup started from the relaxed geometry (the H state's scf.in) with H
    moved by `shift` A along the softest H mode of the FD Hessian (curvature -0.45 eV/A2: force ~0.14 eV/A at 0.3 A,
    above forc_conv_thr 1e-3 Ry/bohr = 0.026 eV/A). Then submit.sh's 3x3x1 SCF gives its dE_H; FD afterwards."""
    src = os.path.join(GRAPHENE, motif, state)
    fd = os.path.join(FD, "%s_%s" % (motif, state))
    meta = json.load(open(os.path.join(src, "meta.json")))
    ih = meta["ih"]
    at = structure(open(os.path.join(src, "scf.in")).read())
    forces, _ = disp_forces(fd)
    H = np.array([-(forces[(ih, a, 1)] - forces[(ih, a, -1)])[ih] / (2 * DELTA) for a in range(3)])
    w, v = np.linalg.eigh((H + H.T) / 2)
    assert w[0] < 0, w
    at.positions[ih] += shift * v[:, 0]
    text = open(os.path.join(src, "relax.in")).read()
    nat = int(re.search(r"nat = (\d+)", text).group(1))
    lines = text.split("\n")
    i = lines.index("ATOMIC_POSITIONS angstrom") + 1
    for k in range(nat):          # new positions, if_pos flags (fixed anchor) kept
        tok = lines[i + k].split()
        assert tok[0] == at[k].symbol or re.sub(r"\d+$", "", tok[0]) == at[k].symbol
        lines[i + k] = "  %-3s %14.8f %14.8f %14.8f" % (tok[0], *at.positions[k]) + "".join(" " + t for t in tok[4:])
    meta.update({"state": state + "t", "start": "relaxed %s (scf.in) with H moved %.2f A along its softest Gamma FD mode "
                 "(%.3f eV/A2, direction %s)" % (state, shift, w[0], np.round(v[:, 0], 3).tolist())})
    path = os.path.join(GRAPHENE, motif, state + "t")
    if os.path.exists(path):
        print("exists, kept", path); return
    os.makedirs(path)
    open(os.path.join(path, "relax.in"), "w").write("\n".join(lines))
    json.dump(meta, open(os.path.join(path, "meta.json"), "w"), indent=1)
    print("written", os.path.relpath(path, os.path.dirname(ROOT)), "| curvature %.3f eV/A2" % w[0])


def h2_corr(T=T0):
    """G - E_pot of H2 (eV) at T and 1 bar, and its harmonic energy (eV)."""
    from bench import gas
    thermo, e = gas("H2", "pbe_d3")
    return thermo.get_gibbs_energy(T, 101325.0, verbose=False) - thermo.potentialenergy, e


def relax_mag(hrun):
    text = open(os.path.join(hrun, "relax.out")).read() if os.path.exists(os.path.join(hrun, "relax.out")) else ""
    m = re.findall(r"total magnetization\s+=\s+(-?\d+\.\d+)", text)
    return float(m[-1]) if m else np.nan


def analyse():
    g_h2, e_h2 = h2_corr()
    print("H2: harmonic %.0f cm-1, ZPE %.4f eV, G_corr(%.2f K, 1 bar) %.4f eV" % (e_h2[-1] * CM1, e_h2[-1] / 2, T0,
                                                                                 g_h2))
    meta_of = {n: (h, m) for n, h, m in sites()}
    paths = sorted(glob.glob(os.path.join(FD, "*")))
    names = {os.path.basename(p) for p in paths}
    rows = []
    for path in paths:
        mfd = json.load(open(os.path.join(path, "meta.json")))
        name = os.path.basename(path)
        base = name[5:] if name.startswith("k331_") else name[:-len(TM)] if name.endswith(TM) else name
        hrun = meta_of.get(base, (None,))[0]
        row = {"run": name, "motif": mfd["system"], "state": mfd["state"], "k": mfd["k"],
               "spin": mfd.get("spin", "free"), "superseded": name + TM in names}   # a spin-fixed rerun replaces it
        eq = os.path.join(path, "relax.out")
        flags = []
        if not (os.path.exists(eq) and converged(open(eq).read())):
            rows.append(dict(row, flag="not run or equilibrium not converged"))
            continue
        row["mag_eq"] = total_mag(open(eq).read())
        row["mag_relax"] = relax_mag(hrun) if hrun else np.nan
        if abs(abs(row["mag_eq"]) - abs(row["mag_relax"])) > 0.05:
            flags.append("eq |m| differs from the Gamma relaxation")
        forces, mags = disp_forces(path)
        ih = mfd["ih"]
        if len(forces) < 6:
            rows.append(dict(row, flag="%d of 6 displacements" % len(forces)))
            continue
        if any(abs(m - row["mag_eq"]) > 0.05 for m in mags.values()):
            flags.append("a displacement in another spin state")
        atoms = structure(open(os.path.join(path, "relax.in")).read())
        e, asym = partial_modes(atoms, [ih], forces)
        nu = e * CM1
        if (e < 0).any():
            flags.append("imaginary H mode")
        if (np.abs(nu) < SOFT).any():
            flags.append("mode < %.0f cm-1" % SOFT)
        fv = f_vib(e, T0)
        row.update({"nu1_cm1": nu[0], "nu2_cm1": nu[1], "nu3_cm1": nu[2], "ZPE_H": f_vib(e, 0),
                    "Fvib_H": fv, "G_corr_H2": g_h2, "corr": fv - g_h2 / 2, "asym_eV_A2": asym,
                    "flag": "; ".join(flags)})
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(DATA, "dgh_fvib.csv"), index=False, float_format="%.5f")
    print(df.drop(columns=["G_corr_H2"], errors="ignore").to_string(index=False, float_format="%.3f"))
    done = df[~df.superseded].dropna(subset=["corr"]) if "corr" in df else df.iloc[:0]
    if len(done):
        print("\ncorr = F_vib(H*) - G_corr(H2)/2 (replaces +0.24 eV): mean %.3f, min %.3f, max %.3f eV (n = %d)" % (
            done["corr"].mean(), done["corr"].min(), done["corr"].max(), len(done)))
    if len(done):
        corr_used(df).to_csv(os.path.join(DATA, "dgh_corr.csv"), index=False, float_format="%.5f")


def corr_used(df):
    """One correction per H state (user, 12-10) -> data/dgh_corr.csv. A spin-fixed rerun (_tm) replaces its original;
    if the rerun has no value the original is used (spin state changes corr by <= 0.007 eV over 11 pairs). No value at
    all, or imaginary H modes (H on a Gamma saddle; dG_H then an upper bound), -> median of the regular values."""
    g = df[(df.k == "gamma") & ~df.run.str.endswith(TM)].set_index("run")
    tm = df[df.run.str.endswith(TM)].set_index("run")
    ok = lambda r: pd.notna(r["corr"]) and "imaginary" not in str(r["flag"])
    vals = {}
    for run, r in g.iterrows():
        t = tm.loc[run + TM] if run + TM in tm.index else None
        if t is not None and pd.notna(t["corr"]):
            vals[run] = (t, "spin-fixed rerun " + run + TM)
        elif t is not None and pd.notna(r["corr"]):
            vals[run] = (r, "original (rerun unconverged; other spin state)")
        else:
            vals[run] = (r, "own")
    med = np.median([v["corr"] for v, _ in vals.values() if ok(v)])
    rows = []
    for run, (v, src) in vals.items():
        if pd.isna(v["corr"]):
            c, src = med, "median (no converged FD)"
        elif "imaginary" in str(v["flag"]):
            c, src = med, "median (imaginary H modes: Gamma saddle, dG_H upper bound)"
        else:
            c = v["corr"]
        rows.append({"run": run, "motif": g.loc[run, "motif"], "state": g.loc[run, "state"], "corr": c,
                     "source": src, "corr_fd": v["corr"], "flag": v["flag"]})
    out = pd.DataFrame(rows)
    print("dgh_corr.csv: %d H states, median %.3f eV; %s" % (len(out), med, out.source.str.split(" ").str[0].value_counts().to_dict()))
    return out


def selftest():
    """H-only partial Hessian of H2 (one H displaced, the other fixed) against the full Hessian: the stretch of a
    diatomic with one end clamped is sqrt(2) lower (mu = m vs m/2), so nu_partial * sqrt(2) = nu_full."""
    from bench import BENCH, final
    path = os.path.join(BENCH, "H2", "vib_pbe_d3")
    eq = final(path)
    forces, _ = disp_forces(path)
    full, _ = partial_modes(eq, [0, 1], forces)
    part, asym = partial_modes(eq, [0], forces)
    print("H2 full %.1f cm-1, H-only %.1f cm-1 x sqrt(2) = %.1f cm-1, asym %.2e" % (
        full[-1] * CM1, part[-1] * CM1, part[-1] * CM1 * np.sqrt(2), asym))
    assert abs(full[-1] - part[-1] * np.sqrt(2)) / full[-1] < 0.01


if __name__ == "__main__":
    {"inputs": inputs, "fix": fix, "tilt": tilt, "analyse": analyse, "selftest": selftest}[sys.argv[1]]()
