"""B4 (paper/stability_plan.md § B): can a Co carbide or nitride be a lower Co sink than Co metal during pyrolysis?

Formation energies of the binaries come from OQMD (PBE(+U) with fitted elemental references, so delta_e is close to
the standard formation enthalpy; queried 2026-12-12 via https://oqmd.org/oqmdapi/formationenergy?composition=<f>,
lowest-hull entry per composition). Materials Project not checked (needs an API key).

Sink test. The site is lost to a compound Co_xA_y if mu_Co(compound) < mu_Co(metal) by more than |dG_f(site)|:
    dmu_Co = [dH_f(Co_xA_y) - y * dmu_A(T, p)] / x        (per Co, vs Co metal; dmu_Co < 0 = better sink)
  - N: dmu_N(T, p) from data/stability_s2_mu_n.csv (mu_N - 1/2 E(N2), PBE-D3 N2 with ZPE), shifted to the
    enthalpy reference of a fitted formation energy: - 1/2 [ZPE(N2) + H298 - H0] = -(0.073 + 0.045) eV per N.
    Max over routes = 1 bar NH3 / 0.05 bar H2 (JANAF route), the strongest nitriding condition considered in S2.
  - C: graphite, dmu_C = 0 (C is in excess). Solid-solid formation entropy is neglected (order 0.01-0.1 eV/f.u.).
Both approximations are ~0.1-0.2 eV per Co; they only matter if |dmu_Co| comes near |dG_f(site)| (1.3 eV).

Output: data/stability_b4_sinks.csv.
"""
import os
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# composition: (x Co, y A, element A, OQMD entry_id, space group, delta_e eV/atom, hull distance eV/atom)
OQMD = {
    "Co2C": (2, 1, "C", 3623, "Pnnm", 0.094, 0.106),
    "Co3C": (3, 1, "C", 8111, "Pnma", 0.117, 0.130),
    "CoC": (1, 1, "C", 1218911, "F-43m", 0.589, 0.598),
    "Co4N": (4, 1, "N", 2035109, "Pm-3m", 0.028, 0.043),
    "Co3N": (3, 1, "N", 1963325, "P-6m2", 0.074, 0.087),
    "Co2N": (2, 1, "N", 3622, "Pnnm", -0.013, 0.000),
    "CoN": (1, 1, "N", 14433, "F-43m", -0.003, 0.006),
}
N_SHIFT = -(0.073 + 0.045)   # eV per N: 1/2 ZPE(N2) and 1/2 [H298 - H0](N2) (JANAF 8.67 kJ/mol)


def main():
    mu = pd.read_csv(os.path.join(ROOT, "data", "stability_s2_mu_n.csv"))
    site = pd.read_csv(os.path.join(ROOT, "data", "stability_free_energy.csv"))
    rows = []
    for T_C in (800, 1000, 1050):
        m = mu[mu.T_C == T_C]
        conds = {"N2 1 bar": m[(m.route == "N2") & (m.p_N2_bar == 1)].dmu_N_eV.iloc[0],
                 "NH3 1 bar / H2 0.05 bar (max mu_N)": m[m.route == "NH3/H2 JANAF"].dmu_N_eV.max()}
        T_K = T_C + 273.15
        dg = {s: float(pd.Series(g.dG_f_eV.values, index=g.T_K.values).reindex(
              sorted(set(g.T_K) | {T_K})).interpolate("index")[T_K]) for s, g in site.groupby("site")}
        for comp, (x, y, el, eid, sg, de, hull) in OQMD.items():
            dH = de * (x + y)                     # eV per formula unit
            for cond, dmu in (conds.items() if el == "N" else [("graphite", 0.0)]):
                dmu_ref = dmu + N_SHIFT if el == "N" else 0.0
                dmu_co = (dH - y * dmu_ref) / x
                rows.append(dict(T_C=T_C, compound=comp, oqmd_entry=eid, spacegroup=sg, dH_f_eV_atom=de,
                                 hull_eV_atom=hull, condition=cond, dmu_A_eV=round(dmu_ref, 3),
                                 dmu_Co_eV=round(dmu_co, 3),
                                 margin_Co_N2OC_eV=round(-dg["Co-N2OC:DV:NONC"] + dmu_co, 3),
                                 margin_Co_N3C_eV=round(-dg["Co-N3C:DV"] + dmu_co, 3)))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(ROOT, "data", "stability_b4_sinks.csv"), index=False)
    best = out.loc[out.groupby("T_C").dmu_Co_eV.idxmin()]
    print(best[["T_C", "compound", "condition", "dmu_Co_eV", "margin_Co_N2OC_eV", "margin_Co_N3C_eV"]].to_string(index=False))


if __name__ == "__main__":
    main()
