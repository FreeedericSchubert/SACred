"""Fig. S1 of the draft: Co d PDOS of Co-N3C:DV and Co-N2OC:DV:NONC, bare vs H on Co, spin up / down (12-11).

    python paper/fig_co_pdos.py     # data/pdos_co_d.csv (site/stability_deck/make_pdos_slide.py), pdos_dband.txt,
                                    # pdos_lowdin.csv -> site/writeup/sacred_co_pdos.pdf (graphicspath of the draft)
Same colours as the deck slide: bare #C2457A solid, H on Co #6A5BC2 dashed (validated pair; the dash carries identity
in greyscale print).
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402
import pandas as pd               # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = lambda f: os.path.join(ROOT, "data", f)                         # noqa: E731
OUT = os.path.join(ROOT, "site", "writeup", "sacred_co_pdos.pdf")
SITES = [("Co-N3C_DV", "Co-N3C"), ("Co-N2OC_DV_NONC", "Co-N2OC")]
STATES = [("H_M", "H on Co", "#6A5BC2", (0, (4, 2))), ("bare", "bare", "#C2457A", "-")]   # bare drawn on top


def main():
    p = pd.read_csv(D("pdos_co_d.csv"))
    p = p[(p.E_eV > -6) & (p.E_eV < 3)]
    eps = {}
    for line in open(D("pdos_dband.txt")):
        if " pdos.tgz " in line:
            f = line.split()
            eps[f[0]] = float(f[3])
    lw = pd.read_csv(D("pdos_lowdin.csv"))
    lw = lw[lw.role == "metal"].set_index("dir").pol_d
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.8), sharey=True)
    for ax, (site, title) in zip(axs, SITES):
        for st, lab, col, ls in STATES:
            d = p[(p.site == site) & (p.state == st)]
            k = "%s/pdos_k4_%s" % (site, st)
            full = "%s ($\\varepsilon_d$ %.2f eV, $m_d$ %.1f $\\mu_\\mathrm{B}$)" % (lab, eps[k], abs(lw[k]) + 0.0)
            ax.plot(d.E_eV, d.up, color=col, ls=ls, lw=1.0, label=full)
            ax.plot(d.E_eV, -d.down, color=col, ls=ls, lw=1.0)
        ax.axhline(0, color="0.6", lw=0.5)
        ax.axvline(0, color="0.4", lw=0.6, ls=":")
        ax.set_title(title, fontsize=9, loc="left")
        ax.set_xlabel("$E - E_\\mathrm{F}$ (eV)")
        ax.set_xlim(-6, 3)
        ax.set_ylim(-9, 9)
        ax.legend(frameon=False, fontsize=7, loc="upper left")
        ax.text(2.9, 8.5, "spin up", ha="right", va="top", fontsize=7, color="0.35")
        ax.text(2.9, -8.5, "spin down", ha="right", va="bottom", fontsize=7, color="0.35")
    axs[0].set_ylabel("Co d PDOS (states/eV)")
    axs[0].set_yticks([-8, -4, 0, 4, 8], ["8", "4", "0", "4", "8"])
    fig.tight_layout()
    fig.savefig(OUT)
    print("wrote", os.path.relpath(OUT, ROOT))


if __name__ == "__main__":
    main()
