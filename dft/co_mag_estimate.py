"""How much of the harmonic mu_Co(T) error (R0 stage 1b) is magnetic and electronic? Rough estimate, not ab initio.

Magnetic: Inden / Hillert-Jarl model as used in SGTE unary data, G_mag = RT ln(beta+1) f(T/Tc), p = 0.28 (hcp/fcc).
Co parameters Tc = 1396 K, beta = 1.35 (SGTE unary, Dinsdale 1991; equations and p checked in the paper, Co values
checked in TDB files citing 91DIN, 2026-12-03; paper/metal_highT_lit.md).
Electronic: Sommerfeld, G_el = -gamma T^2 / 2 with gamma = 4.46 mJ/(mol K^2) (hcp Co single crystal, 0.3-4 K;
Lanchester et al., J. Phys. F 5, 247 (1975); was 4.73 from a compilation until 2026-12-08, paper/metal_highT_lit.md). Experimental gamma likely overstates high-T F_el: Zhang et al. PRB 95, 165126 (2017) give -46 meV/atom
for FM fcc Co at 1768 K vs -72 meV/atom from -gamma T^2/2. Both terms are referred to 298.15 K as the JANAF G - H298 column is.
Electronic (DFT): Fermi-Dirac F_el(T) of FM hcp and fcc Co at the S0 lattice (data/el_fd.csv, dft/el_fd.py), fitted
F = a T^2 + b T^4, U = F - T dF/dT; phase as in bench.py (hcp below 700 K, fcc above), H referred to hcp at 298.15 K.
Input: data/el_fd.csv and the "Co G-H298" rows of data/bench_thermo_pbe_d3.csv (DFT - JANAF, kJ/mol). Output: data/co_mag_el_estimate.csv.
    python dft/co_mag_estimate.py
"""
import os
import numpy as np
import pandas as pd

R = 8.314462618e-3                      # kJ/(mol K)
TC, BETA, P = 1396.0, 1.35, 0.28
GAMMA = 4.46e-6                         # kJ/(mol K^2), Lanchester 1975
EV = 96.485332                         # kJ/mol per eV
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def f_ihj(tau):
    d = 518 / 1125 + 11692 / 15975 * (1 / P - 1)
    if tau <= 1:
        return 1 - (79 / (140 * P * tau) + 474 / 497 * (1 / P - 1) * (tau**3 / 6 + tau**9 / 135 + tau**15 / 600)) / d
    return -(tau**-5 / 10 + tau**-15 / 315 + tau**-25 / 1500) / d


def g_mag(T):
    # IHJ's G_mag -> 0 above Tc and has S = -R ln(beta+1) at 0 K (the paramagnetic entropy sits in its non-magnetic
    # part). The harmonic DFT model has no spin entropy at 0 K, so shift by -RT ln(beta+1): S_mag(0) = 0, S_mag(inf) =
    # R ln(beta+1); H is unchanged.
    return R * T * np.log(BETA + 1) * (f_ihj(T / TC) - 1)


def s_mag(T, h=0.01):
    return -(g_mag(T + h) - g_mag(T - h)) / (2 * h)


def g_minus_h298(g, s, T):
    """G(T) - H(298.15) from G(T) and S at 298.15 K (H = G + TS)."""
    T0 = 298.15
    return g(T) - (g(T0) + T0 * s(T0))


def el_fd():
    """{phase: (F(T), U(T)) in kJ/mol} from the Fermi-Dirac runs (fit residual < 0.3 meV)."""
    d = pd.read_csv(os.path.join(ROOT, "data", "el_fd.csv"))
    out = {}
    for ph in ("Co_hcp", "Co_fcc"):
        x = d[d.system == ph]
        t = x.T_K.values.astype(float)
        (a, b), *_ = np.linalg.lstsq(np.c_[t**2, t**4], x.F_el_eV.values * EV, rcond=None)
        out[ph] = (lambda T, a=a, b=b: a * T**2 + b * T**4, lambda T, a=a, b=b: -a * T**2 - 3 * b * T**4)
    return out


def main():
    fd = el_fd()
    d = pd.read_csv(os.path.join(ROOT, "data", "bench_thermo_pbe_d3.csv"))
    d = d[d.quantity == "Co G-H298"]
    rows = []
    for T, err in zip(d.T_K, d["diff"]):
        mag = g_minus_h298(g_mag, s_mag, T)
        el = g_minus_h298(lambda t: -GAMMA * t * t / 2, lambda t: GAMMA * t, T)
        el_dft = fd["Co_hcp" if T < 700 else "Co_fcc"][0](T) - fd["Co_hcp"][1](298.15)
        rows.append({"T_K": T, "harmonic_error_kJmol": err, "magnetic_kJmol": mag, "electronic_kJmol": el,
                     "residual_kJmol": err + mag + el, "electronic_fd_kJmol": el_dft,
                     "residual_fd_kJmol": err + mag + el_dft, "S_mag_JKmol": 1000 * s_mag(T),
                     "S_el_JKmol": 1000 * GAMMA * T})
    out = pd.DataFrame(rows)
    path = os.path.join(ROOT, "data", "co_mag_el_estimate.csv")
    out.round(3).to_csv(path, index=False)
    print(out.round(2).to_string(index=False))
    print("->", os.path.relpath(path, ROOT))


if __name__ == "__main__":
    main()
