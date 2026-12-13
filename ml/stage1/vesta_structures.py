"""VESTA renders of selected stage-1 structures for the talk notes.

For each structure: cut a cluster (in-plane radius R around Co, PBC unwrapped), write a .vesta file (top view and
a view tilted 70 deg from the top, looking from the side of the H), export PNGs with the local VESTA, then
compose the panels with matplotlib. Wedged H (within 1.25 A of two heavy non-metal atoms) are drawn orange.
VESTA colours otherwise: C brown, N lavender, O red, Co dark blue, H pink-white.

    python ml/stage1/vesta_structures.py   # -> ml/stage1/results/vesta_1H_N3C.png, vesta_dominant.png
    python ml/stage1/vesta_structures.py --compose   # reuse the exported PNGs, only redo the panels
Needs a display (VESTA opens a window for a few seconds per image).
"""
import os
import signal
import subprocess
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402
import numpy as np                # noqa: E402
from ase.geometry import find_mic  # noqa: E402
from ase.io import read           # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
OUT = os.path.join(RES, "vesta")
VESTA = os.path.expanduser("~/programs/VESTA-gtk3")
CO, R, MARGIN, TILT, ZOOM = 70, 5.2, 1.6, 60.0, 2.0
L = 2 * (R + MARGIN)
# VESTA defaults (elements.ini): radius, rgb
EL = {"H": (0.46, (255, 204, 204)), "C": (0.77, (128, 73, 41)), "N": (0.74, (176, 186, 230)),
      "O": (0.74, (255, 3, 0)), "Co": (1.25, (0, 0, 175))}
WEDGED = (0.55, (255, 140, 0))
CUT = {("C", "C"): 1.75, ("C", "N"): 1.75, ("C", "O"): 1.75, ("C", "Co"): 2.15, ("Co", "N"): 2.15,
       ("Co", "O"): 2.15, ("Co", "H"): 1.75, ("C", "H"): 1.3, ("H", "N"): 1.3, ("H", "O"): 1.3, ("H", "H"): 0.9}


def dft(state):
    for a in read(os.path.join(HERE, "dft_states.extxyz"), index=":"):
        if a.info["motif"] == "Co-N3C:DV" and a.info["state"] == state:
            return a
    raise KeyError(state)


def lowest(fname, n, has=None):
    fr = [a for a in read(os.path.join(RES, fname), index=":")
          if a.info["n_H"] == n and (has is None or has in a.info["H_sites"])]
    return min(fr, key=lambda a: a.info["E_mace"])


def h_info(sy, p):
    """per H index: [(heavy index, distance)] within bonding range, wedged flag"""
    out = {}
    for i in np.where(sy == "H")[0]:
        d = np.linalg.norm(p - p[i], axis=1)
        nb = [(j, d[j]) for j in np.argsort(d) if sy[j] != "H" and d[j] < (1.75 if sy[j] == "Co" else 1.6)]
        out[i] = (nb, sum(1 for j, dj in nb if sy[j] != "Co" and dj < 1.25) >= 2)
    return out


def vesta_file(path, sy, idx, xyz, wedged):
    """minimal P1 .vesta file (format 3.5) with per-site colours; xyz in A inside the cubic cell L"""
    f = xyz / L
    els = [e for e in EL if e in set(sy)]
    s = ["#VESTA_FORMAT_VERSION 3.5.4", "", "", "CRYSTAL", "", "TITLE", os.path.basename(path), "",
         "GROUP", "1 1 P 1", "SYMOP",
         " 0.000000  0.000000  0.000000  1  0  0   0  1  0   0  0  1   1",
         " -1.0 -1.0 -1.0  0 0 0  0 0 0  0 0 0", "TRANM 0",
         " 0.000000  0.000000  0.000000  1  0  0   0  1  0   0  0  1", "LTRANSL", " -1",
         " 0.000000  0.000000  0.000000  0.000000  0.000000  0.000000", "LORIENT", " -1   0   0   0   0",
         " 1.000000  0.000000  0.000000  1.000000  0.000000  0.000000",
         " 0.000000  0.000000  1.000000  0.000000  0.000000  1.000000", "LMATRIX",
         " 1.000000  0.000000  0.000000  0.000000", " 0.000000  1.000000  0.000000  0.000000",
         " 0.000000  0.000000  1.000000  0.000000", " 0.000000  0.000000  0.000000  1.000000",
         " 0.000000  0.000000  0.000000", "CELLP",
         " %10.6f %10.6f %10.6f  90.000000  90.000000  90.000000" % (L, L, L),
         "  0.000000   0.000000   0.000000   0.000000   0.000000   0.000000", "STRUC"]
    lab = ["%s%d" % (e, k) for e, k in zip(sy, idx)]
    for n, (e, la, x) in enumerate(zip(sy, lab, f)):
        s.append("%3d %-2s %10s  1.0000  %9.6f  %9.6f  %9.6f    1a       1" % (n + 1, e, la, *x))
        s.append("                            0.000000   0.000000   0.000000  0.00")
    s += ["  0 0 0 0 0 0 0", "THERI 1"] + ["%3d %10s  0.000000" % (n + 1, la) for n, la in enumerate(lab)]
    s += ["  0 0 0", "SHAPE", "  0       0       0       0   0.000000  0   192   192   192   192", "BOUND",
          "       0        1         0        1         0        1", "  0   0   0   0  0", "SBOND"]
    k = 0
    for (a, b), d in CUT.items():
        if a in els and b in els:
            k += 1
            s.append("%3d %5s %5s    0.00000    %.5f  0  1  0  0  1  0.250  2.000 127 127 127" % (k, a, b, d))
    s += ["  0 0 0 0", "SITET"]
    for n, (e, la) in enumerate(zip(sy, lab)):
        r, c = WEDGED if n in wedged else EL[e]
        s.append("%3d %10s  %.4f %3d %3d %3d %3d %3d %3d 204  0" % (n + 1, la, r, *c, *c))
    s += ["  0 0 0 0 0 0", "VECTR", " 0 0 0 0 0", "VECTT", " 0 0 0 0 0", "SPLAN", "  0   0   0   0",
          "LBLAT", " -1", "LBLSP", " -1", "DLATM", " -1", "DLBND", " -1", "DLPLY", " -1", "PLN2D",
          "  0   0   0   0", "ATOMT"]
    for n, e in enumerate(els):
        r, c = EL[e]
        s.append("%3d %10s  %.4f %3d %3d %3d %3d %3d %3d 204" % (n + 1, e, r, *c, *c))
    s += ["  0 0 0 0 0 0", "SCENE", " 1.000000  0.000000  0.000000  0.000000",
          " 0.000000  1.000000  0.000000  0.000000", " 0.000000  0.000000  1.000000  0.000000",
          " 0.000000  0.000000  0.000000  1.000000", "  0.000   0.000", "  0.000", "  %.3f" % ZOOM, "HBOND 0 2", "",
          "STYLE", "DISPF 37753794", "MODEL   0  1  0", "SURFS   0  1  1", "SECTS  32  1", "FORMS   0  1",
          "ATOMS   0  0  1", "BONDS   1", "POLYS   1", "VECTS 1.000000", "FORMP", "  1  1.0   0   0   0",
          "ATOMP", " 24  24   0  50  2.0   0", "BONDP", "  1  16  0.250  2.000 127 127 127", "POLYP",
          " 204 1  1.000 180 180 180", "ISURF", "  0   0   0   0", "TEX3P", "  1  0.00000E+00  1.00000E+00",
          "SECTP", "  1  0.00000E+00  1.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00",
          "CONTR", " 0.1 -1 1 1 10 -1 2 5", " 2 1 2 1", "   0   0   0", "   0   0   0", "   0   0   0",
          "   0   0   0", "HKLPP", " 192 1  1.000 255   0 255", "UCOLP", "   0   0  1.000   0   0   0",
          "COMPS 0", "LABEL 1    12  1.000 0", "PROJT 0  0.962", "BKGRC", " 255 255 255",
          "DPTHQ 1 -0.5000  3.5000"]
    for li in range(4):
        on = li == 0
        s += ["LIGHT%d%s" % (li, " 1" if on else ""), " 1.000000  0.000000  0.000000  0.000000",
              " 0.000000  1.000000  0.000000  0.000000", " 0.000000  0.000000  1.000000  0.000000",
              " 0.000000  0.000000  0.000000  1.000000", " 0.000000  0.000000 20.000000  0.000000",
              " 0.000000  0.000000 -1.000000"]
        s += ["  26  26  26 255", " 179 179 179 255", " 255 255 255 255"] if on else ["   0   0   0   0"] * 3
    s += ["SECCL 0", "", "TEXCL 0", "", "ATOMM", " 204 204 204 255", "  25.600", "BONDM", " 255 255 255 255",
          " 128.000", "POLYM", " 255 255 255 255", " 128.000", "SURFM", "   0   0   0 255", " 128.000", "FORMM",
          " 255 255 255 255", " 128.000", "HKLPM", " 255 255 255 255", " 128.000", ""]
    open(path, "w").write("\n".join(s))


def export(vfile, png, timeout=60):
    """open the .vesta file in VESTA, export the image, close VESTA once the PNG is written"""
    if os.path.exists(png):
        os.remove(png)
    pr = subprocess.Popen(["./VESTA", "-open", vfile, "-export_img", "scale=2", png], cwd=VESTA,
                          stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, start_new_session=True)
    t0, last = time.time(), -1
    try:
        while time.time() - t0 < timeout:
            time.sleep(1.0)
            if os.path.exists(png):
                sz = os.path.getsize(png)
                if sz > 0 and sz == last:
                    return
                last = sz
        raise RuntimeError("VESTA export timed out: " + png)
    finally:
        os.killpg(pr.pid, signal.SIGTERM)
        time.sleep(1.0)


def prepare(tag, a):
    """cluster + two .vesta views; returns text lines on the H positions"""
    sy = np.array(a.get_chemical_symbols())
    p, _ = find_mic(a.positions - a.positions[CO], a.cell, a.pbc)
    hi = h_info(sy, p)
    hs = sorted(hi)
    v = np.sum([p[i, :2] for i in hs], axis=0)
    if np.linalg.norm(v) < 0.5:   # H on opposite sides: orient along the first wedged H
        v = p[[i for i in hs if hi[i][1]][0], :2]
    u = v / np.linalg.norm(v)
    w = np.array([-u[1], u[0]])
    X, Y, Z = p[:, :2] @ u, p[:, :2] @ w, p[:, 2]
    keep = np.where(np.hypot(X, Y) < R)[0]
    wedged = {n for n, i in enumerate(keep) if i in hi and hi[i][1]}
    th = np.radians(-TILT)   # rotate about X: plane seen from the -Y side, +z (H above) points up
    views = {"top": np.c_[X, Y, Z],
             "tilt": np.c_[X, Y * np.cos(th) - Z * np.sin(th), Y * np.sin(th) + Z * np.cos(th)]}
    for view, xyz in views.items():
        vf = os.path.join(OUT, "%s_%s.vesta" % (tag, view))
        vesta_file(vf, sy[keep], keep, xyz[keep] + L / 2, wedged)
    lines = []
    for i in hs:
        nb, wed = hi[i]
        s = ", ".join("%s%d %.2f" % (sy[j], j, d) for j, d in nb) or "no heavy atom within 1.6"
        lines.append(("H (z %+.2f): %s" % (p[i, 2], s), wed))
    return lines


def crop_box(imgs):
    """common bounding box of the non-white pixels"""
    box = [10 ** 9, 10 ** 9, 0, 0]
    for im in imgs:
        nz = np.where(im[..., :3].min(axis=2) < 0.97)
        box = [min(box[0], nz[0].min()), min(box[1], nz[1].min()), max(box[2], nz[0].max()),
               max(box[3], nz[1].max())]
    return box


def figure(cards, out):
    tops = [plt.imread(os.path.join(OUT, t + "_top.png")) for t, _, _ in cards]
    tilts = [plt.imread(os.path.join(OUT, t + "_tilt.png")) for t, _, _ in cards]
    bt, bs = crop_box(tops), crop_box(tilts)
    fig, ax = plt.subplots(2, len(cards), figsize=(4.0 * len(cards), 7.2),
                           gridspec_kw={"height_ratios": [1.0, 0.62]}, squeeze=False)
    for k, (tag, title, lines) in enumerate(cards):
        ax[0, k].imshow(tops[k][bt[0] - 10:bt[2] + 10, bt[1] - 10:bt[3] + 10])
        ax[1, k].imshow(tilts[k][bs[0] - 10:bs[2] + 10, bs[1] - 10:bs[3] + 10])
        ax[0, k].set_title(title, fontsize=10)
        for j, (s, wed) in enumerate(lines):
            ax[1, k].text(0.5, -0.04 - 0.085 * j, s, transform=ax[1, k].transAxes, ha="center", va="top",
                          fontsize=7.8, color="#C05000" if wed else "black", fontweight="bold" if wed else None)
        for a_ in ax[:, k]:
            a_.axis("off")
    fig.text(0.5, 0.012, "Top: top view. Bottom: tilted %d° from the top. Distances in Å, z of H relative to Co "
             "(index 70).\nOrange: H within 1.25 Å of two heavy atoms (wedged into a bond, not physical)."
             % TILT, ha="center", fontsize=8)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.2, wspace=0.04, hspace=0.04)
    fig.savefig(os.path.join(RES, out), dpi=200)
    print("->", os.path.join(RES, out))


def main():
    os.makedirs(OUT, exist_ok=True)
    n3c, n2oc = "partB_Co-N3C_DV_lowest.extxyz", "partB_Co-N2OC_DV_NONC_lowest.extxyz"
    sets = {
        "vesta_1H_N3C.png": [("dft_N50", "DFT relaxed: H on N50", dft("Hdonor_N3")),
                             ("mace_wedge", "MACE v2 relaxed: H in C49-N50 bond", lowest(n3c, 1, has="C49")),
                             ("mace_C41", "MACE v2 = DFT: H on C41", lowest(n3c, 1))],
        "vesta_dominant.png": [("n2oc_3H", "Co-N2OC, lowest 3 H state\n(dominant at every U)", lowest(n2oc, 3)),
                               ("n3c_4H", "Co-N3C, lowest 4 H state\n(dominant from -0.2 V)", lowest(n3c, 4))],
    }
    for out, cs in sets.items():
        cards = []
        for tag, title, a in cs:
            lines = prepare(tag, a)
            for view in ("top", "tilt") if "--compose" not in sys.argv else ():
                export(os.path.join(OUT, "%s_%s.vesta" % (tag, view)), os.path.join(OUT, "%s_%s.png" % (tag, view)))
            cards.append((tag, title, lines))
        figure(cards, out)


if __name__ == "__main__":
    main()
