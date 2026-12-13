"""Bonding check of the graphene SAC sites: builder geometry, xTB start and DFT relaxed geometry.

    python materials/graphene/check_sites.py          # -> data/site_bonding_check.csv, summary on stdout

Bonds: d < 1.15 x (sum of ASE covalent radii), 1.10 x for pairs with a metal (as the viewer). Per geometry and site the script counts bonds of the metal, the donors
and the C atoms within 4 A of the metal, and flags
  C5      a C with 5 or more bonds (pentavalent)
  C4p     a C with 4 bonds whose neighbours are all within 0.6 A of its plane height (planar four-coordinate C)
  Mplan6  a metal with >= 5 bonds, all neighbours within 0.6 A of the metal height (planar hexa/pentacoordinate)
  Xover   N with > 3, O with > 2, S with > 3 bonds (metal bond included)
  close   a non-bonded-looking contact: any pair < 0.85 x (sum of covalent radii)
  Mlow    a metal with < 3 bonds (left the site)
  lost    a donor farther than 1.25 x (r_M + r_X) from the metal (donor_ratio_max)
  extraMC a non-donor atom closer than 1.10 x (r_M + r_X) to the metal (extra_ratio; the metal bonds into the sheet)
Library mode (`library`): every data/screen/xtb/*/*.xyz at the viewer's bond rule (1.18 x Cordero radii), counting
planar metals with >= 5 drawn bonds and planar C with 4 drawn bonds -> data/site_bonding_library.csv. In DV sites
these are mostly the two C atoms of a pentagon at 2.35-2.5 A from the metal (the pentagon diagonal), drawn as bonds.
Geometries: build = materials/graphene/sites.py build(motif); xtb = data/screen/xtb/<dir>/bare.xyz (the DFT start);
dft = last frame of dft/runs/graphene/<dir>/bare/relax.out.
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
from ase.data import covalent_radii
from ase.io import read

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "materials", "graphene"))
from sites import METALS, build  # noqa: E402

RUNS = os.path.join(ROOT, "dft", "runs", "graphene")
XTB = os.path.join(ROOT, "data", "screen", "xtb")
OUT = os.path.join(ROOT, "data", "site_bonding_check.csv")
MULT, CLOSE, FLAT = 1.15, 0.85, 0.6
MULT_M = 1.10           # bond factor for pairs with a metal (12-11; the DV pentagon diagonal M...C is not a bond)
MAXB = {"N": 3, "O": 2, "S": 3}


def bonds(atoms):
    """Neighbour lists (minimum image) and the closest contact ratio d / (r_i + r_j)."""
    d = atoms.get_all_distances(mic=True)
    r = covalent_radii[atoms.numbers]
    rr = r[:, None] + r[None, :]
    np.fill_diagonal(d, 99.0)
    tm = np.isin(atoms.get_chemical_symbols(), list(METALS))
    mult = np.where(tm[:, None] | tm[None, :], min(MULT, MULT_M), MULT)   # metal pairs: tighter, as in the viewer
    nb = [list(np.nonzero(d[i] < mult[i] * rr[i])[0]) for i in range(len(atoms))]
    return nb, d / rr, d


def check(atoms, idonors=None):
    nb, ratio, d = bonds(atoms)
    sym = atoms.get_chemical_symbols()
    z = atoms.positions[:, 2]
    im = next(i for i, s in enumerate(sym) if s in METALS)
    near = [i for i in range(len(atoms)) if d[im, i] < 4.0 and i != im]
    flags, notes = [], []
    for i in near:
        n = len(nb[i])
        if sym[i] == "C" and n >= 5:
            flags.append("C5")
            notes.append("C%d:%d(%s)" % (i, n, "".join(sorted(sym[j] for j in nb[i]))))
        elif sym[i] == "C" and n == 4 and all(abs(z[j] - z[i]) < FLAT for j in nb[i]):
            flags.append("C4p")
            notes.append("C%d:4p(%s)" % (i, "".join(sorted(sym[j] for j in nb[i]))))
        if sym[i] in MAXB and n > MAXB[sym[i]]:
            flags.append("Xover")
            notes.append("%s%d:%d(%s)" % (sym[i], i, n, "".join(sorted(sym[j] for j in nb[i]))))
    nm = len(nb[im])
    planar = all(abs(z[j] - z[im]) < FLAT for j in nb[im])
    if nm >= 5 and planar:
        flags.append("Mplan%d" % nm)
    if nm < 3:
        flags.append("Mlow")
    iu = np.triu_indices(len(atoms), 1)
    if (ratio[iu] < CLOSE).any():
        flags.append("close")
        k = int(np.argmin(ratio[iu]))
        notes.append("close %s%d-%s%d %.2f A" % (sym[iu[0][k]], iu[0][k], sym[iu[1][k]], iu[1][k], d[iu][k]))
    extra = {}
    if idonors is not None:
        rm = covalent_radii[atoms.numbers[im]] + covalent_radii[atoms.numbers]
        q = d[im] / rm
        dr = max(q[k] for k in idonors)
        er, ei = min((q[k], k) for k in range(len(atoms)) if k != im and k not in idonors)
        flags += (["lost"] if dr > 1.25 else []) + (["extraMC"] if er < 1.10 else [])
        if er < 1.10:
            notes.append("M-%s%d %.2f A" % (sym[ei], ei, d[im, ei]))
        extra = dict(donor_ratio_max=round(float(dr), 2), extra_ratio=round(float(er), 2))
    return dict(**extra, M_cn=nm, M_bonded="".join(sorted(sym[j] for j in nb[im])),
                M_dz=round(float(z[im] - np.median(z[[i for i in range(len(atoms)) if sym[i] == "C"]])), 2),
                M_planar=planar, flags=" ".join(sorted(set(flags))), notes="; ".join(notes))


LOST, EXTRA = 1.25, 1.10    # donor bond broken above LOST x (r_M + r_X); non-donor atom bonded below EXTRA x


def classify(atoms, imetal, idonors):
    """Is the relaxed state still the built site? Returns None (yes) or dict(kind, text):
      left     no donor within LOST x (r_M + r_X): the metal left the site
      partial  some donor bonds broken
      extra    a sheet atom that is not a donor within EXTRA x (r_M + r_X) of the metal
    H atoms and an axial ligand (non-H atoms after the metal) are not counted as extra. Indices 0-based; texts number
    atoms from 1 (as the viewer). Used by dft/analyse.py (columns site_bare, site_H) and site/viewer/export.py."""
    sym = atoms.get_chemical_symbols()
    idonors = list(idonors)
    if imetal >= len(sym) or any(k >= len(sym) or sym[k] not in ("N", "O", "S", "Se", "C") for k in idonors):
        return None
    r = covalent_radii[atoms.numbers]
    dm = atoms.get_distances(imetal, list(range(len(atoms))), mic=True)
    q = dm / (r[imetal] + r)
    m = sym[imetal]
    zc = np.median(atoms.positions[[i for i, s in enumerate(sym) if s == "C"], 2])
    dz = atoms.positions[imetal, 2] - zc
    gone = [k for k in idonors if q[k] > LOST]
    lst = ", ".join("%s%d %.2f \u00c5" % (sym[k], k + 1, dm[k]) for k in gone)
    extra = sorted([k for k in range(imetal) if k not in idonors and sym[k] != "H" and q[k] < EXTRA], key=lambda k: q[k])
    # every bad metal contact, for the viewer (0-based indices): broken donor bonds ("lost") and bonds to non-donors
    marks = [dict(i=int(imetal), j=int(k), d=round(float(dm[k]), 3), kind="lost") for k in gone] + \
        [dict(i=int(imetal), j=int(k), d=round(float(dm[k]), 3), kind="extra") for k in extra]
    if gone and len(gone) == len(idonors):
        return dict(kind="left", marks=marks, text="%s left the site: %.1f \u00c5 above the sheet, no donor bonded (%s). "
                                                   "Not a single-atom site." % (m, dz, lst))
    if gone:
        return dict(kind="partial", marks=marks, text="%s partly detached: %d of %d donor bonds broken (%s); %s %.1f "
                                                      "\u00c5 above the sheet." % (m, len(gone), len(idonors), lst, m, dz))
    if extra:
        ex = ", ".join("%s%d (%.2f \u00c5)" % (sym[k], k + 1, dm[k]) for k in extra)
        return dict(kind="extra", marks=marks, text="%s also bonds to %s, which %s not a donor: the site is not the "
                                                    "built motif." % (m, ex, "is" if len(extra) == 1 else "are"))
    return None


def main():
    rows = []
    for meta_f in sorted(glob.glob(os.path.join(RUNS, "*", "bare", "meta.json"))):
        d = meta_f.split(os.sep)[-3]
        if d.startswith("_"):
            continue
        meta = json.load(open(meta_f))
        motif = meta["motif"]
        geoms = {}
        try:
            geoms["build"] = build(motif, gate=False)[0]
        except Exception as e:  # noqa: BLE001
            print(d, "build failed:", e)
        x = os.path.join(XTB, d, "bare.xyz")
        if os.path.exists(x):
            geoms["xtb"] = read(x)
            geoms["xtb"].cell, geoms["xtb"].pbc = (geoms.get("build") or geoms["xtb"]).cell, True
        out = os.path.join(RUNS, d, "bare", "relax.out")
        if os.path.exists(out):
            try:
                geoms["dft"] = read(out, index=-1)
            except Exception as e:  # noqa: BLE001
                print(d, "relax.out unreadable:", e)
        for g, a in geoms.items():
            rows.append(dict(dir=d, motif=motif, geometry=g, **check(a, meta["idonors"] if g == "dft" else None)))
    df = pd.DataFrame(rows)
    df.to_csv(OUT, index=False)
    print("wrote", os.path.relpath(OUT, ROOT), len(df), "rows,", df.dir.nunique(), "sites")
    for g in ("build", "xtb", "dft"):
        s = df[df.geometry == g]
        bad = s[s["flags"].fillna("") != ""]
        print("\n== %s: %d of %d flagged" % (g, len(bad), len(s)))
        print(bad["flags"].str.split().explode().value_counts().to_string())
    return df


def library(mult=1.18):
    """All xTB library geometries at the viewer's bond rule (site/viewer/src/components/StructureView.jsx)."""
    global MULT
    MULT, rows = mult, []
    for f in sorted(glob.glob(os.path.join(XTB, "*", "*.xyz"))):
        a = read(f)
        a.pbc = False                       # xyz without cell; the site sits in the middle of the sheet
        if not any(s in METALS for s in a.get_chemical_symbols()):
            continue
        r = check(a)
        rows.append(dict(dir=f.split(os.sep)[-2], state=os.path.basename(f)[:-4], **r))
    df = pd.DataFrame(rows).fillna("")
    out = OUT.replace("check", "library")
    df.to_csv(out, index=False)
    print("wrote", os.path.relpath(out, ROOT), len(df), "geometries at", mult, "x radii")
    print(df["flags"].str.split().explode().value_counts().to_string())


if __name__ == "__main__":
    library() if sys.argv[1:] == ["library"] else main()
