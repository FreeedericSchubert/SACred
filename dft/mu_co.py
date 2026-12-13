"""mu_Co(T) of bulk Co for S1/S2 (decided 2026-12-03, paper/stability_plan.md, Method):

    mu_Co(T) = E_static(hcp, same method as the site) + ZPE(hcp, PBE-D3 phonons) + [G(T) - H(0 K)]_JANAF

JANAF Co-002 (data/janaf/): hcp below 700 K, fcc above, transition enthalpy and magnetic C_p peak included.
G - H(0) = -T [-(G - H298)/T] + [H298 - H(0)], H298 - H(0) = 4.771 kJ/mol. Why: the harmonic PBE-D3 mu_Co is 0.06-0.10 eV
too high at 1000-1300 K (data/bench_thermo_pbe_d3.csv); lattice (quasi- and anharmonic), magnetic and electronic terms
(data/co_mag_el_estimate.csv, paper/metal_highT_lit.md) are all in the experimental table.
Columns (eV per Co): janaf = G - H(0) from JANAF; zpe = ZPE of hcp Co (PBE-D3, phonopy, R0 stage 1b);
mu_minus_E_static = zpe + janaf (add E_static of hcp Co at the site's method); harmonic = the phonon-only value
(E0(phase) - E0(hcp) + F_vib(phase), lower of hcp and fcc) and harmonic - JANAF route.
    python dft/mu_co.py   -> data/mu_co_janaf.csv
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bench import DATA, EV, T_GRID, janaf, solid

H298_MINUS_H0 = 4.771                     # kJ/mol, JANAF Co-002 (H(0) - H298 = -4.771)


def main():
    temps = np.concatenate([[0.0], T_GRID])
    j = janaf("Co")
    ph = {s: solid(s, "pbe_d3", temps) for s in ("Co_hcp", "Co_fcc")}
    e0 = ph["Co_hcp"][0]
    zpe = ph["Co_hcp"][1][0]                                       # F_vib(0 K) = ZPE
    rows = []
    for k, T in enumerate(temps):
        g = 0.0 if T == 0 else (-T * j[T][2] / 1000 + H298_MINUS_H0) / EV
        harm = min(ph[s][0] - e0 + ph[s][1][k] for s in ph)
        rows.append({"T_K": T, "phase_janaf": "hcp" if T < 700 else "fcc", "janaf_G_minus_H0_eV": g,
                     "zpe_hcp_pbe_d3_eV": zpe, "mu_minus_E_static_eV": zpe + g, "harmonic_eV": harm,
                     "harmonic_minus_janaf_eV": harm - (zpe + g)})
    out = pd.DataFrame(rows)
    path = os.path.join(DATA, "mu_co_janaf.csv")
    out.to_csv(path, index=False, float_format="%.5f")
    print(out.round(4).to_string(index=False))
    print("->", os.path.relpath(path, os.path.dirname(DATA)))


if __name__ == "__main__":
    main()
