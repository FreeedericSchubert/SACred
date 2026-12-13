"""B1 of paper/stability_plan.md, round 1: formation free energy of the N4:DV reference sites (known fate in
pyrolysis) at the S0 level, against the metal sink that fits each metal.

    python dft/b1_analyse.py   -> data/stability_b1.csv (per site, T, sink), printed summary

E_f = E(M-N4:DV, tight_bare) - E(_ref/site_N4_DV_tight) - E_bulk(M) per atom; S0 settings (PBE-D3, 3x3x1 k, tight
thresholds), bulk = runs/bulk/<M>_tight (Cu: the energy of accepted.txt, the last "!" is spurious).
dG_f(T) = E_f + dF_vib - [mu_M(T) - E_bulk], mu_M(T) - E_bulk = ZPE + [G(T) - H(0)]_JANAF as dft/mu_co.py:
    Co: Co-002 (cr), ZPE of hcp Co from PBE-D3 phonons (data/mu_co_janaf.csv);
    Fe: Fe-003 (ref), Cu: Cu-001 (ref, solid to 1358 K), Zn: Zn-004 (cr,l; the liquid above 1180 K); ZPE of these
    three from the Debye model, 9/8 k theta_D (Kittel theta_D: Fe 470, Cu 343, Zn 327 K; for Co it gives 0.043 eV
    vs 0.040 eV from the phonons).
Zn vapour sink (the fate channel of Zn, boils at 1180 K): mu_Zn(g)(T, p) = mu_Zn(cr,l)(T) + dfH298(g) + [G - H298]_g
    - [G - H298]_cl + kT ln(p / 1 bar), Zn-005, p_Zn = 1, 1e-3, 1e-6 bar.
dF_vib: no S1 finite differences for the B1 sites yet. Stand-in = mean of the two Co sites at T
(data/stability_free_energy.csv, -0.24 eV at 1100 K, -0.34 eV at 1300 K), +-0.1 eV as the guess of its error;
dG_f_noVib is given too. Not in this round: N loss (S2) and escape (S3), the channel B1 expects for Cu-N4.
"""
import os
import re
import sys

import numpy as np
import pandas as pd
from ase.units import Ry, kB

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bench import DATA, EV, final
from make_inputs import ROOT

G = os.path.join(ROOT, "graphene")
SITES = {"Co": "Co-N4_DV", "Fe": "Fe-N4_DV", "Zn": "Zn-N4_DV", "Cu": "Cu-N4_DV"}
FATE = {"Co": "survive", "Fe": "survive", "Zn": "fail", "Cu": "fail"}     # stability_plan § B1, sac_synthesis_lit.md
TABLE = {"Co": "Co-002", "Fe": "Fe-003", "Cu": "Cu-001", "Zn": "Zn-004"}
THETA_D = {"Fe": 470.0, "Cu": 343.0, "Zn": 327.0}
TEMPS = (1073.15, 1173.15, 1273.15, 1323.15, 1373.15)                    # 800-1100 C
P_ZN = (1.0, 1e-3, 1e-6)                                                # bar
DFV_ERR = 0.1                                                            # eV, guess for the stand-in dF_vib


def janaf_rows(code):
    """{T: (-(G-H298)/T J/(K mol), H-H298 kJ/mol, dfH kJ/mol)}; whitespace split, so the transition rows (spaces
    instead of tabs) are kept, unlike bench.janaf."""
    rows = {}
    for line in open(os.path.join(DATA, "janaf", code + ".txt")).read().splitlines()[2:]:
        p = line.split()
        try:
            t, gef, h, dfh = float(p[0]), float(p[3]) if p[3] != "INFINITE" else np.nan, float(p[4]), float(p[5])
        except (ValueError, IndexError):
            continue
        rows[t] = (gef, h, dfh)
    return rows


def g_minus_h298(code, T):
    """G(T) - H298 in eV per atom, linear in T between the JANAF rows (error < 1 meV on a 100 K grid)."""
    r = janaf_rows(code)
    ts = np.array(sorted(t for t in r if t > 0))
    g = np.array([-t * r[t][0] / 1000 for t in ts])
    return float(np.interp(T, ts, g)) / EV


def h298_minus_h0(code):
    return -janaf_rows(code)[0.0][1] / EV


def mu_minus_e(metal, T):
    """mu_M(T) - E_static per atom (eV): ZPE + [G(T) - H(0)]_JANAF."""
    if metal == "Co":
        zpe = float(pd.read_csv(os.path.join(DATA, "mu_co_janaf.csv")).zpe_hcp_pbe_d3_eV.iloc[0])
    else:
        zpe = 9 / 8 * kB * THETA_D[metal]
    return zpe + g_minus_h298(TABLE[metal], T) + h298_minus_h0(TABLE[metal])


def zn_gas_shift(T, p):
    """mu_Zn(g)(T, p) - mu_Zn(cr,l)(T), eV per atom."""
    dfh = janaf_rows("Zn-005")[298.15][2] / EV
    return dfh + g_minus_h298("Zn-005", T) - g_minus_h298("Zn-004", T) + kB * T * np.log(p)


def e_bulk(metal):
    path = os.path.join(ROOT, "bulk", metal + "_tight")
    if metal == "Cu":                       # accepted.txt: the final SCF after "Begin final coordinates"
        e = float(re.search(r"(-\d+\.\d+) Ry", open(os.path.join(path, "accepted.txt")).read()).group(1))
        return e * Ry
    a = final(path)
    return a.get_potential_energy() / len(a)


def dfvib_standin(T):
    df = pd.read_csv(os.path.join(DATA, "stability_free_energy.csv"))
    m = df.groupby("T_K").dF_vib_eV.mean()
    return float(np.interp(T, m.index.values, m.values))


def main():
    e_empty = final(os.path.join(G, "_ref", "site_N4_DV_tight")).get_potential_energy()
    gam = pd.read_csv(os.path.join(DATA, "stability_graphene.csv")).set_index("motif")
    rows = []
    for metal, d in SITES.items():
        site = final(os.path.join(G, d, "tight_bare"))
        eb = e_bulk(metal)
        e_f = site.get_potential_energy() - e_empty - eb
        motif = d.replace("_", ":")
        ef_gamma = float(gam.E_f[motif]) if motif in gam.index else np.nan
        sinks = [("bulk", None)] + ([("Zn(g)", p) for p in P_ZN] if metal == "Zn" else [])
        for T in TEMPS:
            dfv = dfvib_standin(T)
            for sink, p in sinks:
                dmu = mu_minus_e(metal, T) + (zn_gas_shift(T, p) if p else 0.0)
                rows.append({"site": motif, "metal": metal, "fate_exp": FATE[metal], "T_K": T, "sink": sink,
                             "p_bar": p if p else np.nan, "E_f_eV": e_f, "E_f_gamma_eV": ef_gamma,
                             "mu_minus_E_bulk_eV": dmu, "dG_f_noVib_eV": e_f - dmu, "dF_vib_standin_eV": dfv,
                             "dG_f_eV": e_f + dfv - dmu, "dG_f_max_eV": e_f + dfv + DFV_ERR - dmu})
    df = pd.DataFrame(rows)
    out = os.path.join(DATA, "stability_b1.csv")
    df.to_csv(out, index=False, float_format="%.4f")
    print("E_f (S0, PBE-D3, vs bulk metal; Gamma protocol in brackets):")
    for m, g in df.groupby("metal", sort=False):
        print("  %s-N4:DV %.3f eV (%.3f), expected: %s" % (m, g.E_f_eV.iloc[0], g.E_f_gamma_eV.iloc[0], FATE[m]))
    tab = df.pivot_table(index=["site", "sink", "p_bar"], columns="T_K", values="dG_f_eV", dropna=False, sort=False)
    print("dG_f (eV) with the stand-in dF_vib (Co sites); + %.1f eV for the upper bound:" % DFV_ERR)
    print(tab.dropna(how="all").to_string(float_format="%.2f"))
    # p_Zn at which Zn-N4 and Zn vapour are in balance: dG_f(p) = dG_f(1 bar) - kT ln p = 0
    z = df[(df.metal == "Zn") & (df.p_bar == 1.0)]
    print("p_Zn* (bar) below which Zn-N4:DV loses Zn to the vapour (stand-in dF_vib / +%.1f eV):" % DFV_ERR)
    for _, r in z.iterrows():
        kt = kB * r.T_K
        print("  %.0f K: %.1e / %.1e" % (r.T_K, np.exp(r.dG_f_eV / kt), np.exp(r.dG_f_max_eV / kt)))
    print("written", os.path.relpath(out, os.path.dirname(DATA)))


if __name__ == "__main__":
    main()
