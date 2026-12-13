"""Figures of selected stage-1 structures for the talk notes (top view + side view per structure, zoomed on the
Co site). H atoms are numbered; their distances to the nearest heavy atoms are listed under each panel.
Red ring = H within 1.25 A of two heavy (non-metal) atoms, i.e. H wedged into a C-N bond (not physical).

    python ml/stage1/plot_structures.py   # -> ml/stage1/results/fig_1H_N3C.png, fig_dominant.png
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402
import numpy as np                # noqa: E402
from ase.geometry import find_mic  # noqa: E402
from ase.io import read           # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
CO = 70
COL = {"C": "#9a9a9a", "N": "#3050F8", "O": "#FF0D0D", "Co": "#F090A0", "H": "#FFFFFF"}
RAD = {"C": 0.30, "N": 0.30, "O": 0.30, "Co": 0.42, "H": 0.22}
RED = "#D62728"


def frames(fname):
    return read(os.path.join(RES, fname), index=":")


def dft(state):
    for a in read(os.path.join(HERE, "dft_states.extxyz"), index=":"):
        if a.info["motif"] == "Co-N3C:DV" and a.info["state"] == state:
            return a
    raise KeyError(state)


def lowest(fname, n, has=None):
    fr = [a for a in frames(fname) if a.info["n_H"] == n and (has is None or has in a.info["H_sites"])]
    return min(fr, key=lambda a: a.info["E_mace"])


def h_info(sy, p):
    """per H: list of (heavy index, distance) within bonding range, and whether it is wedged"""
    out = {}
    for i in np.where(sy == "H")[0]:
        d = np.linalg.norm(p - p[i], axis=1)
        nb = [(j, d[j]) for j in np.argsort(d) if sy[j] != "H" and d[j] < (1.75 if sy[j] == "Co" else 1.6)]
        wedged = sum(1 for j, dj in nb if sy[j] != "Co" and dj < 1.25) >= 2
        out[i] = (nb, wedged)
    return out


def bonds(sy, p):
    out = []
    for i in range(len(sy)):
        for j in range(i + 1, len(sy)):
            pair = {sy[i], sy[j]}
            cut = (0.9 if pair == {"H"} else 1.75 if pair == {"H", "Co"} else 1.3 if "H" in pair
                   else 2.15 if "Co" in pair else 1.75)
            if np.linalg.norm(p[i] - p[j]) < cut:
                out.append((i, j))
    return out


def draw(ax, sy, xy, depth, bl, hi, focus, hnum, fade=True):
    for i, j in bl:
        al = 1.0 if (i in focus and j in focus) or not fade else 0.35
        ax.plot(*np.c_[xy[i], xy[j]], color="#444444", lw=1.3, alpha=al, zorder=1)
    for k, i in enumerate(np.argsort(depth)):
        wed = sy[i] == "H" and hi[i][1]
        al = 1.0 if i in focus or not fade else 0.35
        ax.add_patch(plt.Circle(xy[i], RAD[sy[i]], fc=COL[sy[i]], ec=RED if wed else "black",
                                lw=2.4 if wed else 0.7, alpha=al, zorder=2 + 0.01 * k))
    for i, n in hnum.items():
        ax.text(xy[i, 0] + 0.33, xy[i, 1] + 0.33, "H%d" % n, fontsize=8, color=RED if hi[i][1] else "black",
                ha="center", va="center", zorder=20, fontweight="bold")
    ax.set_aspect("equal")
    ax.axis("off")


def card(axt, axs, title, a, half):
    sy = np.array(a.get_chemical_symbols())
    p, _ = find_mic(a.positions - a.positions[CO], a.cell, a.pbc)
    hi = h_info(sy, p)
    hs = sorted(hi)
    focus = {CO} | set(hs) | {j for i in hs for j, _ in hi[i][0]}
    # in-plane frame: x along the mean H direction from Co (so the H sit left/right of Co in the side view)
    v = np.sum([p[i, :2] for i in hs], axis=0) if hs else np.array([1.0, 0.0])
    if np.linalg.norm(v) < 0.5:
        v = p[hs[-1], :2] if hs else np.array([1.0, 0.0])
    u = v / np.linalg.norm(v)
    w = np.array([-u[1], u[0]])
    x, y = p[:, :2] @ u, p[:, :2] @ w
    c = np.array([np.mean(x[list(focus)]), np.mean(y[list(focus)])])
    sel = np.where((np.abs(x - c[0]) < half + 0.6) & (np.abs(y - c[1]) < half + 0.6))[0]
    m = {k: n for n, k in enumerate(sel)}
    sy2, xy, z = sy[sel], np.c_[x[sel], y[sel]] - c, p[sel, 2]
    bl = [(m[i], m[j]) for i, j in bonds(sy, p) if i in m and j in m]
    hi2 = {m[i]: v for i, v in hi.items() if i in m}
    foc2 = {m[i] for i in focus if i in m}
    hnum = {m[i]: n + 1 for n, i in enumerate(hs) if i in m}
    draw(axt, sy2, xy, z, bl, hi2, foc2, hnum, fade=False)
    for i in foc2:   # names of the heavy atoms bonded to H
        if sy2[i] not in ("H", "Co"):
            axt.text(xy[i, 0] - 0.05, xy[i, 1] - 0.5, "%s%d" % (sy2[i], sel[i]), fontsize=7, color="#555555",
                     ha="center", va="center", zorder=20)
    axt.set_xlim(-half, half)
    axt.set_ylim(-half, half)
    axt.set_title(title, fontsize=9.5)
    # side view: x vs z, viewed along w; atoms far from the viewer faded
    draw(axs, sy2, np.c_[xy[:, 0], z], -xy[:, 1], bl, hi2, foc2, hnum)
    axs.axhline(0, color="#cccccc", lw=0.6, zorder=0)
    axs.set_xlim(-half, half)
    axs.set_ylim(-1.9, 1.9)
    lines = []
    for n, i in enumerate(hs):
        nb, wed = hi[i]
        s = ", ".join("%s%d %.2f" % (sy[j], j, d) for j, d in nb) or "no heavy atom < 1.6"
        lines.append(("H%d: %s, z %+.2f" % (n + 1, s, p[i, 2]), RED if wed else "black"))
    for k, (s, col) in enumerate(lines):
        axs.text(0.5, -0.08 - 0.13 * k, s, transform=axs.transAxes, fontsize=7.5, color=col, ha="center", va="top")
    return len(lines)


def figure(cards, out, half=3.2):
    fig, ax = plt.subplots(2, len(cards), figsize=(3.6 * len(cards), 6.4),
                           gridspec_kw={"height_ratios": [1.0, 0.6]}, squeeze=False)
    for k, (t, a) in enumerate(cards):
        card(ax[0, k], ax[1, k], t, a, half)
    fig.text(0.5, 0.012, "Top: top view. Bottom: side view (z, Å; plane at z = 0, rear atoms faded). "
             "Distances in Å (Co index 70). Red ring / red text: H within 1.25 Å of two heavy atoms.",
             ha="center", fontsize=8)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.17, wspace=0.05, hspace=0.05)
    fig.savefig(os.path.join(RES, out), dpi=200)
    print("->", os.path.join(RES, out))


def main():
    n3c, n2oc = "partB_Co-N3C_DV_lowest.extxyz", "partB_Co-N2OC_DV_NONC_lowest.extxyz"
    figure([("DFT relaxed: H on N50 (Hdonor_N3)", dft("Hdonor_N3")),
            ("MACE v2 relaxed: H wedged into C49-N50", lowest(n3c, 1, has="C49")),
            ("MACE v2 = DFT: H on C41 (lowest 1 H)", lowest(n3c, 1))], "fig_1H_N3C.png")
    figure([("Co-N2OC, lowest 3 H state\n(dominant at every U in MACE v2)", lowest(n2oc, 3)),
            ("Co-N3C, lowest 4 H state\n(dominant from -0.2 V in MACE v2)", lowest(n3c, 4))], "fig_dominant.png")


if __name__ == "__main__":
    main()
