# Harmonic ΔG_H instead of the fixed +0.24 eV (plan 2026-12-10, for approval)

Decision (user, 2026-12-10): replace the Nørskov 2005 constant (+0.24 eV) in ΔG_H by harmonic free energies, as in
Vijay et al., ACS Catal. 2020 (SI Note 15, checked in the SI PDF: "Harmonic approximation for the adsorbate and Ideal
gas approximation for gas phase species", ASE thermochemistry; Table S2 lists 3 modes for H* on DV2N, i.e. only the
adsorbate is displaced).

## Definition
ΔG_H(298.15 K) = ΔE_H + F_vib(H*) − ½ G_corr(H₂)
- ΔE_H = E(site+H) − E(site) − ½E(H₂), unchanged (`dft/analyse.py`, Γ relaxation, 3×3×1 SCF).
- F_vib(H*) = Σ over the 3 H modes [ε/2 + kT ln(1 − e^(−ε/kT))] (ASE `HarmonicThermo` Helmholtz energy).
  Only the H atom is displaced, the site is held fixed; the change of the site's own modes is neglected (as Vijay).
- G_corr(H₂) = ZPE + ∫C_p dT − TS at 1 bar (ASE `IdealGasThermo`, linear, σ = 2, spin 0), PBE-D3 frequency
  4372 cm⁻¹ and geometry from R0 (`data/bench_thermo_pbe_d3.csv`, ZPE 0.271 eV).
- Expected size: ½ TS(H₂) ≈ 0.20 eV and ZPE(H*) − ½ZPE(H₂) ≈ 0.0–0.1 eV, so per-site corrections of ~0.2–0.3 eV
  instead of 0.24 eV; the ranking moves by a few hundredths of an eV, sites with soft H modes more.

## Calculations
1. Scope: the 141 graphene H states in `data/dgh_graphene.csv` (H_M 120, H_S 21; the one row without ΔG_H skipped → 140) and the
   4 MoS₂ rows (`data/dgh_mos2.csv`), so the whole table uses one definition.
2. Geometry and settings: the relaxed H structure of each row (Γ, 40/200 Ry, the ΔG_H setup). The geometry is a
   minimum at Γ, so the finite differences run at Γ too. Central differences ±0.01 Å (bench.DELTA) on the H atom,
   6 SCFs + 1 equilibrium SCF per site, restarting from the equilibrium density. Spin check as in S1: |m| of every
   displacement within 0.05 μB of the equilibrium, otherwise flagged.
3. One k-point check: Co-N3C:DV H_M also at 3×3×1 (7 SCFs) for Γ vs 3×3×1 H frequencies.
4. Cost: ~2 min per Γ SCF at 24 cores (H_M relax: 17 SCF steps in 37 min) → ~15 min per site; 145 sites ≈ 36 h at
   24 cores ≈ 870 core-h. Chunks of 15 sites per job (16 cores, 16 GB, 6 h; ~10 jobs), list in `dft/dgh_fd.txt`.
5. Code: new `dft/dgh_fd.py` (`inputs`, `analyse`, `selftest`), reusing `s1_fd.py`/`bench.py` helpers.
   `analyse` → `data/dgh_modes.csv` (3 frequencies per row, flags) and `data/dgh_fvib.csv`.

## Checks
- Imaginary H mode: the H structure is not a minimum at Γ (flag; recheck that row's relaxation, no silent drop).
- Modes < 100 cm⁻¹ flagged (largest −TS, least reliable in the harmonic approximation); no frequency floor.
- Self-test: the H-only partial Hessian of H₂ (one H displaced, the other fixed) vs the full one (known limit).

## Downstream (after the runs, per CLAUDE.md)
`dft/analyse.py` gets `dG_H` (harmonic) and keeps `dG_H_n05` (+0.24 eV) for comparison; rerun `dft/spin.py`,
`dft/check_sample.py`, `paper/open_questions.py`, `paper/approach.py`, `ml/al_candidates.py`; update `data/paper/`,
the draft method (Eq. ΔG_H, the +0.24 eV text and the Co-N4 literature comparison), and the R0 dashboard CSVs.
The xTB calibration (fit to DFT ΔG_H) is refitted on the new values.
