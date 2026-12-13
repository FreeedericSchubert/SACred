"""How much do the headline energies move with the cutoff, the k mesh and the cell size?

    bash dft/sync.sh pull && python dft/convergence.py     # -> data/dft_convergence.csv, data/dft_convergence.md

Runs (dft/make_inputs.py convergence): single points at the relaxed structures of the screen, so the differences are
those of the setting at a fixed geometry.
- ecut60: 60/480 Ry instead of 40/200 Ry (dG_H; E_f with the metal-free site and the bulk metal at 60/480 Ry).
- k551: 5x5x1 k instead of 3x3x1 (dG_H; E_f with the metal-free site at 5x5x1, bulk unchanged).
- cell9: the relaxed 6x6 site inside a 9x9 cell with 2x2x1 k, the same k density (dG_H only): the interaction
  between periodic images of the site at a fixed local geometry.
A single point that starts from scratch can converge to another spin state than the screen's relaxation. The table
gives the total magnetization of each structure (screen -> setting); a second start with a larger moment
(<run>_hs, make_inputs.CONV_SPIN) is used where they differed, and the lower energy counts.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from analyse import BULK, DG_CORR, RUNS, bulk_energy, scf_energy   # noqa: E402
from make_inputs import CONV, CONV_SITES                           # noqa: E402

DATA = os.path.join(HERE, "..", "data")
# runs given up: no dG_H for that setting
NOT_CONVERGED = {("Ni-N3:SV", "cell9"): "the bare SCF swings between 0 and 1.6 muB and did not converge in two jobs "
                                       "(5.7 h and 7.1 h on 24 cores); stopped on 30 Oct 2026"}


def energy(path, single=False):
    """Energy (eV) of a run: from scf.out, or from relax.out for a single point (gamma_only)."""
    return scf_energy(os.path.join(path, "relax.out" if single else "scf.out"))[0]


def lowest(path):
    """(energy, total magnetization) of a single point, the lower of its finished starts (<path>, <path>_hs)."""
    runs = [scf_energy(os.path.join(p, "relax.out")) for p in [path] + glob.glob(path + "_hs")]
    runs = [r for r in runs if np.isfinite(r[0])]
    return min(runs) if runs else (np.nan, np.nan)


def main():
    stab = pd.read_csv(os.path.join(DATA, "stability_graphene.csv")).set_index("motif")
    e_h2 = energy(os.path.join(RUNS, "_ref", "H2"))
    rows = []
    for motif, env in CONV_SITES.items():
        d = os.path.join(RUNS, motif.replace(":", "_"))
        metal = motif.split("-")[0]
        (e_bare, m_bare), (e_hm, m_hm) = (scf_energy(os.path.join(d, s, "scf.out")) for s in ("bare", "H_M"))
        e_site, m_site = scf_energy(os.path.join(RUNS, "_ref", "site_" + env, "scf.out"))
        dg0 = e_hm - e_bare - e_h2 / 2 + DG_CORR
        ef0 = stab.E_f.get(motif, np.nan)
        for setting in CONV:
            b, mb = lowest(os.path.join(d, "conv_%s_bare" % setting))
            h, mh = lowest(os.path.join(d, "conv_%s_H_M" % setting))
            h2 = energy(os.path.join(RUNS, "_ref", "H2_" + setting), True)
            dg = h - b - h2 / 2 + DG_CORR
            row = {"site": motif, "setting": setting, "dG_H_screen": dg0, "dG_H": dg, "d_dG_H": dg - dg0,
                   "E_f_screen": ef0, "E_f": np.nan, "d_E_f": np.nan, "mag_bare_screen": m_bare, "mag_bare": mb,
                   "mag_H_screen": m_hm, "mag_H": mh, "mag_site_screen": m_site, "mag_site": np.nan}
            if setting != "cell9":
                site, row["mag_site"] = lowest(os.path.join(RUNS, "_ref", "site_%s_%s" % (env, setting)))
                bulk = (energy(os.path.join(BULK, metal + "_ecut60"), True) / bulk_atoms(metal)
                        if setting == "ecut60" else bulk_energy(metal))
                row["E_f"] = b - site - bulk
                row["d_E_f"] = row["E_f"] - ef0
            rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(DATA, "dft_convergence.csv"), index=False, float_format="%.3f")
    fmt = lambda v: "%+.3f" % v if np.isfinite(v) else "running"     # noqa: E731
    mag = lambda a, b: "%+.1f -> %s" % (a, "%+.1f" % b if np.isfinite(b) else "-")     # noqa: E731
    lines = ["# Convergence of the headline energies (single points at the relaxed structures)", "",
             "| site | setting | dG_H screen | dG_H | change | E_f screen | E_f | change "
             "| magnetization bare, H, site |",
             "|---|---|---|---|---|---|---|---|---|"]
    given_up = lambda r, v: "not converged" if (r.site, r.setting) in NOT_CONVERGED else fmt(v)     # noqa: E731
    no_ef = lambda r, v: "-" if r.setting == "cell9" else fmt(v)     # noqa: E731
    lines += ["| %s | %s | %s | %s | %s | %s | %s | %s | %s; %s; %s |" % (
              r.site, r.setting, fmt(r.dG_H_screen), given_up(r, r.dG_H), given_up(r, r.d_dG_H), fmt(r.E_f_screen),
              no_ef(r, r.E_f), no_ef(r, r.d_E_f), mag(r.mag_bare_screen, r.mag_bare), mag(r.mag_H_screen, r.mag_H),
              mag(r.mag_site_screen, r.mag_site)) for r in df.itertuples()]
    lines += ["", "Energies in eV, total magnetization in muB (screen -> setting; the sign of a moment is arbitrary). "
              "Screen: 40/200 Ry, 3x3x1 k, 6x6 cell. E_f is not computed in the 9x9 cell."]
    lines += ["%s, %s: %s." % (site, setting, why) for (site, setting), why in NOT_CONVERGED.items()]
    open(os.path.join(DATA, "dft_convergence.md"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


def bulk_atoms(metal):
    """Atoms in the bulk cell of a metal (the energy of the single point is per cell)."""
    from ase.io import read
    return len(read(os.path.join(BULK, metal + "_ecut60", "relax.in"), format="espresso-in"))


if __name__ == "__main__":
    main()
