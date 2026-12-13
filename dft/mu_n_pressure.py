"""Shift of the N chemical potential with N2 partial pressure (ideal gas), 2026-12-02.

mu_N(T, p) = 1/2 mu_N2(T, p); the pressure term is 1/2 kT ln(p/1 bar). ASE IdealGasThermo, N2 fundamental
2329.9 cm^-1, linear, sigma = 2. Lower end of the S2 mu_N range for Ar-flow pyrolysis (N2-flow recipes have p ~ 1 bar).
   python dft/mu_n_pressure.py   -> data/mu_n_pressure.csv
Columns: T_C, p_bar, mu_N_rel (mu_N - 1/2 (E + ZPE) of N2, eV/N), shift_vs_1bar (eV/N).
"""
import os

import pandas as pd
from ase import Atoms
from ase.thermochemistry import IdealGasThermo
from ase.units import invcm

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W = 2329.9 * invcm
th = IdealGasThermo(vib_energies=[W], geometry="linear", atoms=Atoms("N2", positions=[[0, 0, 0], [0, 0, 1.0977]]),
                    symmetrynumber=2, spin=0, potentialenergy=0.0)
rows = []
for tc in (800, 900, 1000, 1050):
    g1 = th.get_gibbs_energy(tc + 273.15, 1e5, verbose=False)
    for p in (1.0, 1e-2, 1e-4, 1e-6):
        g = th.get_gibbs_energy(tc + 273.15, p * 1e5, verbose=False)
        rows.append({"T_C": tc, "p_bar": p, "mu_N_rel": (g - W / 2) / 2, "shift_vs_1bar": (g - g1) / 2})
out = pd.DataFrame(rows)
out.to_csv(os.path.join(ROOT, "data", "mu_n_pressure.csv"), index=False, float_format="%.4f")
print(out.to_string(index=False))
