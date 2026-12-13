"""Löwdin charges and d moments of the metal (and H, donors) from projwfc.x outputs (12-11).

    python dft/lowdin.py                     # pdos_k4_{bare,H_M} of the two Co sites -> data/pdos_lowdin.csv
    python dft/lowdin.py runs/graphene/*/pdos_scf_bare   # any PDOS dirs (descriptor test), same columns

Reads projwfc_scf.out(.gz) (3x3x1 SCF; falls back to projwfc.out.gz) and the valence table of relax.out.
charge = Z_valence - Löwdin total (positive = electrons lost); polarization = spin up - spin down (μ_B).
Löwdin charges depend on the basis (spilling ~0.01 here): compare states and sites, do not read them as oxidation states.
"""
import glob
import gzip
import json
import os
import re
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "data", "pdos_lowdin.csv")
DEFAULT = [os.path.join(HERE, "runs", "graphene", s, "pdos_k4_" + t)
           for s in ("Co-N3C_DV", "Co-N2OC_DV_NONC") for t in ("bare", "H_M")]
NUM = r"(-?\d+\.\d+)"


def read(path):
    return (gzip.open(path, "rt") if path.endswith(".gz") else open(path)).read()


def species(d):
    """element per atom (ATOMIC_POSITIONS of relax.in) and Z_valence per element (relax.out)."""
    inp = read(os.path.join(d, "relax.in")).split("ATOMIC_POSITIONS")[1].splitlines()[1:]
    el = [l.split()[0] for l in inp if len(l.split()) >= 4 and re.match(r"[A-Z][a-z]?$", l.split()[0])]
    tab = read(os.path.join(d, "relax.out")).split("atomic species   valence")[1].split("\n\n")[0]
    zv = dict(re.findall(r"^\s+([A-Z][a-z]?)\s+(\d+\.\d+)\s+\d+\.\d+\s+\1", tab, re.M))
    return el, {k: float(v) for k, v in zv.items()}


def lowdin(d):
    f = [p for p in (os.path.join(d, n) for n in ("projwfc_scf.out.gz", "projwfc_scf.out", "projwfc.out.gz", "projwfc.out"))
         if os.path.exists(p)][0]
    txt = read(f).split("Lowdin Charges:")[-1]
    blocks = re.split(r"\n\s+Atom #\s*(\d+):", txt)[1:]
    el, zv = species(d)
    meta = json.load(open(os.path.join(d, "meta.json")))
    want = {meta["imetal"] + 1: "metal"} | {i + 1: "donor" for i in meta.get("idonors", [])}
    want |= {i + 1: "H" for i, e in enumerate(el) if e == "H"}
    rows = []
    for n, b in zip(blocks[::2], blocks[1::2]):
        n = int(n)
        if n not in want:
            continue
        tot, s, p, dd = map(float, re.search(r"total charge =\s*%s, s =\s*%s, p =\s*%s, d =\s*%s" % (NUM, NUM, NUM, NUM), b).groups())
        pol = re.search(r"polarization =\s*%s, s =\s*%s, p =\s*%s, d =\s*%s" % (NUM, NUM, NUM, NUM), b)
        e = el[n - 1]
        rows.append(dict(dir=os.path.relpath(d, os.path.join(HERE, "runs", "graphene")), motif=meta["motif"],
                         state=meta["state"], atom=n, element=e, role=want[n], total=tot, s=s, p=p, d=dd,
                         charge=zv[e] - tot, pol=float(pol.group(1)) if pol else 0.0,
                         pol_d=float(pol.group(4)) if pol else 0.0, source=os.path.basename(f)))
    return rows


def main(dirs):
    t = pd.DataFrame([r for d in dirs for r in lowdin(d)])
    out = OUT if dirs == DEFAULT else OUT.replace(".csv", "_all.csv")
    t.to_csv(out, index=False, float_format="%.4f")
    m = t[t.role.isin(["metal", "H"])]
    print(m[["dir", "element", "total", "d", "charge", "pol", "pol_d"]].to_string(index=False))
    print("->", os.path.relpath(out, ROOT))


if __name__ == "__main__":
    main([os.path.abspath(p) for a in sys.argv[1:] for p in sorted(glob.glob(a))] or DEFAULT)
