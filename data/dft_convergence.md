# Convergence of the headline energies (single points at the relaxed structures)

| site | setting | dG_H screen | dG_H | change | E_f screen | E_f | change | magnetization bare, H, site |
|---|---|---|---|---|---|---|---|---|
| Co-N2OC:DV:NONC | ecut60 | +0.033 | +0.033 | +0.001 | -1.572 | -1.572 | -0.000 | +0.7 -> +0.7; +0.0 -> +0.0; +1.8 -> +1.8 |
| Co-N2OC:DV:NONC | k551 | +0.033 | +0.036 | +0.004 | -1.572 | -1.570 | +0.002 | +0.7 -> +0.8; +0.0 -> +0.0; +1.8 -> +1.8 |
| Co-N2OC:DV:NONC | cell9 | +0.033 | -0.220 | -0.253 | -1.572 | - | - | +0.7 -> -0.7; +0.0 -> +0.0; +1.8 -> - |
| Co-N3C:DV | ecut60 | -0.045 | -0.044 | +0.001 | -2.667 | -2.667 | +0.000 | -0.5 -> -0.5; -0.0 -> -0.0; +1.0 -> +1.0 |
| Co-N3C:DV | k551 | -0.045 | -0.054 | -0.008 | -2.667 | -2.656 | +0.012 | -0.5 -> -0.6; -0.0 -> -0.0; +1.0 -> +1.0 |
| Co-N3C:DV | cell9 | -0.045 | -0.002 | +0.044 | -2.667 | - | - | -0.5 -> +0.6; -0.0 -> +0.0; +1.0 -> - |
| Ni-N3:SV | ecut60 | -0.020 | -0.020 | +0.000 | +0.517 | +0.498 | -0.018 | -1.6 -> +1.6; +1.8 -> -1.8; +0.6 -> +0.6 |
| Ni-N3:SV | k551 | -0.020 | -0.047 | -0.027 | +0.517 | +0.522 | +0.006 | -1.6 -> -1.7; +1.8 -> -1.9; +0.6 -> -0.5 |
| Ni-N3:SV | cell9 | -0.020 | not converged | not converged | +0.517 | - | - | -1.6 -> -; +1.8 -> +1.9; +0.6 -> - |

Energies in eV, total magnetization in muB (screen -> setting; the sign of a moment is arbitrary). Screen: 40/200 Ry, 3x3x1 k, 6x6 cell. E_f is not computed in the 9x9 cell.
Ni-N3:SV, cell9: the bare SCF swings between 0 and 1.6 muB and did not converge in two jobs (5.7 h and 7.1 h on 24 cores); stopped on 30 Oct 2026.
