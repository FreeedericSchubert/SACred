"""Electronic free energy F_el(T) from Fermi-Dirac smearing at the physical temperature (Mermin finite-T DFT, as in
Zhang et al., PRB 95, 165126 (2017)); paper/metal_highT_lit.md, point 2 and 4.

Why: (1) bulk Co: replace the Sommerfeld estimate -gamma T^2/2 (experimental gamma) in dft/co_mag_estimate.py by DFT,
so the split of the harmonic mu_Co(T) error into electronic / magnetic / rest is better founded; (2) sites: the
electronic term of S1, Delta F_el = F_el(Co site) - F_el(empty site) - F_el(Co bulk); JANAF cannot give the site side.

Per system one job (dft/runs/fd_el/<system>): relax.in = SCF with the S0 settings (MV 0.01 Ry) at the S0 geometry,
the T -> 0 reference E_0; post.sh then runs fd_<T>.in (smearing 'fd', degauss = k_B T), each restarted from the
previous density. Geometry, cutoffs, spin and D3 as S0 (D3 does not change F at fixed geometry).
F_el(T) = F_FD(T) - E_0 ('!' total energy of pw.x is the Mermin free energy F = E - TS). Fixed lattice and
geometry, ferromagnetic Co: the electronic term at the 0 K structure, as Zhang 2017's "ideal lattice" values.

    python dft/el_fd.py inputs     # -> dft/runs/fd_el/<system>, list in dft/el_fd.txt (paths relative to dft/)
    python dft/el_fd.py analyse    # -> data/el_fd.csv
"""
import os
import re
import sys

import numpy as np
import pandas as pd
from ase.io import read

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bench import final, labels_of, with_structure, write
from make_inputs import ROOT

KB_RY = 8.617333262e-5 / 13.605693123     # Ry/K
RY = 13.605693123                         # eV
OUT = os.path.join(ROOT, "fd_el")
T_BULK = (300, 500, 700, 900, 1000, 1100, 1200, 1300, 1500)
T_SITE = (700, 1000, 1300)
# bulk: denser than S0's 16x16x10 / 16x16x16, so the 300-700 K points are k-converged; 30 bands (2 x 17 e-: default
# 21) keep the Fermi-Dirac tail at 1500 K (kT 0.13 eV) inside the band set
SYSTEMS = {   # name: (S0 run, geometry file or None = last structure of relax.out, k mesh or None = S0's, temps)
    "Co_hcp": ("bulk/Co_tight", None, (24, 24, 16), T_BULK),
    "Co_fcc": ("bulk/Co_fcc_tight", None, (24, 24, 24), T_BULK),
    "Co-N3C_DV": ("graphene/Co-N3C_DV/tight_bare", "accepted.extxyz", None, T_SITE),
    "site_N3C_DV": ("graphene/_ref/site_N3C_DV_tight", None, None, T_SITE),
    "Co-N2OC_DV_NONC": ("graphene/Co-N2OC_DV_NONC/tight_bare", None, None, T_SITE),
    "site_N2OC_DV_NONC": ("graphene/_ref/site_N2OC_DV_NONC_tight", None, None, T_SITE),
}
RES_BULK = "NTASKS=8\nMEM=8G\nHOURS=4\n"
RES_SITE = "NTASKS=16\nMEM=20G\nHOURS=6\n"     # S0 empty site: 19 SCFs in 4 h at 24 cores; here 4 SCFs
POST = """# Fermi-Dirac SCFs, low to high T, each restarted from the previous density (same prefix, /dev/shm)
for f in fd_*.in; do      # zero-padded names: the glob runs them in T order
    o=${f%.in}.out
    grep -q "convergence has been achieved" "$o" 2>/dev/null && grep -q "JOB DONE" "$o" && continue
    mpirun pw.x -nk 2 -in "$f" > "$o"
done
for f in fd_*.in; do grep -q "convergence has been achieved" "${f%.in}.out" && grep -q "JOB DONE" "${f%.in}.out" || exit 1; done
"""


def fermi_dirac(text, T):
    text = re.sub(r"smearing = '\S+'", "smearing = 'fd'", text)
    text = re.sub(r"degauss = \S+", "degauss = %.7f" % (KB_RY * T), text)
    return text.replace("&ELECTRONS\n", "&ELECTRONS\n  startingwfc = 'file'\n  startingpot = 'file'\n")


def inputs():
    made = []
    for name, (src, geo, kpts, temps) in SYSTEMS.items():
        src = os.path.join(ROOT, src)
        template = open(os.path.join(src, "relax.in")).read()
        atoms = read(os.path.join(src, geo)) if geo else final(src)
        labels = labels_of(template)
        assert [a.symbol for a in atoms] == labels, name
        ref = with_structure(template, atoms, labels, kpts=kpts)
        if kpts:
            ref = ref.replace("  nspin = 2\n", "  nspin = 2\n  nbnd = 30\n")
        files = {"fd_%04d.in" % T: fermi_dirac(ref, T) for T in temps}
        path = os.path.join(OUT, name)
        write(path, ref, {"system": name, "stage": "electronic free energy, Fermi-Dirac (paper/metal_highT_lit.md)",
                          "start": "S0 geometry of " + os.path.relpath(src, ROOT) + (" (%s)" % geo if geo else ""),
                          "T_K": list(temps), "kpts": list(kpts) if kpts else "as S0"},
              resources=RES_BULK if kpts else RES_SITE, post=POST, files=files)
        made.append(os.path.relpath(path, os.path.dirname(ROOT)))
    open(os.path.join(os.path.dirname(ROOT), "el_fd.txt"), "w").write("\n".join(made) + "\n")
    print("\n".join(made))


def scf(path):
    """(F in eV, -TS in eV, total magnetisation in muB) of a converged pw.x SCF, else None."""
    if not os.path.exists(path):
        return None
    t = open(path).read()
    if "convergence has been achieved" not in t or "JOB DONE" not in t:
        return None
    f = float(re.findall(r"!\s+total energy\s+=\s+(-?[\d.]+) Ry", t)[-1])
    ts = re.findall(r"smearing contrib\. \(-TS\)\s+=\s+(-?[\d.]+) Ry", t)
    mag = re.findall(r"total magnetization\s+=\s+(-?[\d.]+)", t)
    return f * RY, float(ts[-1]) * RY if ts else np.nan, float(mag[-1]) if mag else np.nan


def analyse():
    rows = []
    for name, (src, geo, kpts, temps) in SYSTEMS.items():
        d = os.path.join(OUT, name)
        nat = int(re.search(r"nat = (\d+)", open(os.path.join(d, "relax.in")).read()).group(1))
        ref = scf(os.path.join(d, "relax.out"))
        if ref is None:
            print(name, "reference not done")
            continue
        for T in temps:
            r = scf(os.path.join(d, "fd_%04d.out" % T))
            if r is None:
                continue
            per = nat if kpts else 1            # bulk per Co atom, sites per cell
            rows.append({"system": name, "T_K": T, "F_el_eV": (r[0] - ref[0]) / per, "TS_el_eV": -r[1] / per,
                         "mag_muB": r[2] / per, "mag_ref_muB": ref[2] / per, "per": "atom" if kpts else "cell"})
    out = pd.DataFrame(rows)
    if out.empty:
        print("no finished runs")
        return
    # formation-side combination: site - empty site - Co bulk (fcc: the stable phase above 700 K)
    piv = out.pivot_table(index="T_K", columns="system", values="F_el_eV")
    for site, empty in (("Co-N3C_DV", "site_N3C_DV"), ("Co-N2OC_DV_NONC", "site_N2OC_DV_NONC")):
        if {site, empty}.issubset(piv.columns):
            d = piv[site] - piv[empty]
            for T, v in d.dropna().items():
                row = {"system": "dF_el %s - empty" % site, "T_K": T, "F_el_eV": v, "per": "formation"}
                rows.append(row)
                if "Co_fcc" in piv.columns and not np.isnan(piv.loc[T, "Co_fcc"]):
                    rows.append({**row, "system": "dF_el %s - empty - Co fcc" % site, "F_el_eV": v - piv.loc[T, "Co_fcc"]})
    out = pd.DataFrame(rows)
    path = os.path.join(os.path.dirname(ROOT), "..", "data", "el_fd.csv")
    out.round(5).to_csv(os.path.normpath(path), index=False)
    print(out.round(4).to_string(index=False))
    print("->", os.path.relpath(os.path.normpath(path), os.path.dirname(os.path.dirname(ROOT))))


if __name__ == "__main__":
    {"inputs": inputs, "analyse": analyse}[sys.argv[1]]()
