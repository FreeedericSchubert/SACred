# Other spin states at the screen's geometries (Block 4)

| site | structure | start | magnetization screen -> start | E(start) - E(screen) (eV) |
|---|---|---|---|---|
| Co-N2OC:DV:NONC | H_M | hs | +0.0 -> +0.0 | -0.000 |
| Co-N2OC:DV:NONC | H_M | nm | +0.0 -> +0.0 | +0.001 |
| Co-N2OC:DV:NONC | bare | hs | +0.7 -> -0.7 | -0.000 |
| Co-N2OC:DV:NONC | bare | nm | +0.7 -> +0.0 | +0.105 |
| Co-N2O:SV | bare | hs | -0.0 -> -2.5 | -0.554 |
| Co-N3C:DV | H_M | hs | -0.0 -> -0.0 | -0.000 |
| Co-N3C:DV | H_M | nm | -0.0 -> +0.0 | +0.001 |
| Co-N3C:DV | bare | hs | -0.5 -> -0.5 | -0.000 |
| Co-N3C:DV | bare | nm | -0.5 -> +0.0 | +0.159 |
| Co-N4:DV | H_M | hs | -0.0 -> +0.0 | -0.000 |
| Co-N4:DV | H_M | nm | -0.0 -> +0.0 | +0.001 |
| Co-N4:DV | bare | hs | -0.9 -> -0.9 | -0.000 |
| Co-N4:DV | bare | nm | -0.9 -> +0.0 | +0.140 |
| Co-O3:SV | bare | hs | -0.0 -> +0.9 | -0.672 |
| Cu-NSC:SV | bare | hs | +0.0 -> +0.1 | -0.000 |
| Cu-S2O:SV | bare | hs | +0.0 -> +1.0 | -0.006 |
| Fe-N2OC:DV:CNNO | bare | hs | +0.1 -> -2.1 | -0.439 |
| Fe-NOC2:DV:CCNO | bare | hs | -0.1 -> -2.9 | -0.894 |
| Ni-N2S2:DV:cis5 | bare | hs | +0.1 -> +0.2 | -0.000 |
| Ni-O2C2:DV:trans | bare | hs | +0.0 -> +0.0 | -0.000 |
| Ni-S4:DV | bare | hs | +0.0 -> +0.0 | -0.000 |
| Ru-S2O2:DV:trans | bare | hs | +0.0 -> +0.0 | -0.000 |
| Zn-O3:SV | bare | hs | -0.0 -> +1.2 | -0.004 |

| site | dG_H screen | dG_H with the lowest single points | change | lower states (> 0.05 eV) | relaxed in the lower state: E - E(screen) (magnetization) | dG_H used (bare reference) |
|---|---|---|---|---|---|---|
| Co-N2O:SV | -0.950 | -0.396 | +0.554 | 1 | -0.554 (-2.5) | -0.396 (bare_hs) |
| Co-N2OC:DV:NONC | +0.033 | +0.033 | +0.000 | 0 | - | +0.033 (bare) |
| Co-N3C:DV | -0.045 | -0.045 | +0.000 | 0 | - | -0.045 (bare) |
| Co-N4:DV | +0.047 | +0.047 | +0.000 | 0 | - | +0.047 (bare) |
| Co-O3:SV | -1.491 | -0.818 | +0.672 | 1 | -0.666 (-0.8) | -0.824 (bare_hs) |
| Cu-NSC:SV | +0.233 | +0.233 | +0.000 | 0 | - | +0.233 (bare) |
| Cu-S2O:SV | -0.155 | -0.149 | +0.006 | 0 | - | -0.152 (bare) |
| Fe-N2OC:DV:CNNO | -0.264 | +0.175 | +0.439 | 1 | +0.099 (+0.4) | +0.175 (spin_bare_hs) |
| Fe-NOC2:DV:CCNO | -0.716 | +0.179 | +0.894 | 1 | -0.894 (-2.9) | +0.179 (bare_hs) |
| Ni-N2S2:DV:cis5 | +1.191 | +1.191 | +0.000 | 0 | - | +1.191 (bare) |
| Ni-O2C2:DV:trans | +0.826 | +0.826 | +0.000 | 0 | - | +0.826 (bare) |
| Ni-S4:DV | +1.452 | +1.452 | +0.000 | 0 | - | +1.452 (bare) |
| Ru-S2O2:DV:trans | -0.360 | -0.360 | +0.000 | 0 | - | -0.360 (bare) |
| Zn-O3:SV | +0.944 | +0.948 | +0.004 | 0 | - | +0.944 (bare) |

hs: the metal one muB above its screen moment, 1 muB on each N, O and S; nm: not spin-polarised. Single points at the screen's relaxed geometry, so a lower state would drop further on relaxation; a lower bare state is then relaxed in that state as in the screen (Gamma, then the 3x3x1 SCF; dft/make_inputs.py spin_relax). dG_H used: data/dgh_graphene.csv, whose bare reference is the lowest relaxed bare state, or a spin single point more than 0.05 eV below it where the relaxation fell back into another state (dft/analyse.py).
