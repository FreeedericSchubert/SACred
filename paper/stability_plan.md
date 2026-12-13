# Pyrolysis stability: harmonic ab initio thermodynamics (plan, 2026-12-01)

Sites: Co-N3C:DV and Co-N2OC:DV:NONC. Question: does Co stay in its site for 1 h at 800–1000 °C?
Status 2026-12-08: R0, S0, S1, S2 and S3 done at PBE-D3; S4 not triggered. Open items: `project.md` §6. Every Curta step needs the user's OK.

## Planning estimates (not for the draft)
Computed with ASE ideal gas, harmonic oscillators, and the experimental N2 stretch.

| quantity | 800 °C | 1000 °C |
|---|---|---|
| kT | 0.092 eV | 0.110 eV |
| μ_N2(T, 1 bar) − E − ZPE, per N | −1.11 eV | −1.35 eV |
| ΔF_vib of 3 Co modes, ω_site/ω_bulk = 1.5 / 2 | 0.11 / 0.19 eV | 0.13 / 0.23 eV |
| prefactor ×10 → shift of 1 h E_a threshold | 0.21 eV | 0.25 eV |

Consequences:
- Co loss to bulk Co. E_f is −2.67 eV (Co-N3C:DV) and −1.57 eV (Co-N2OC:DV:NONC). The vibrational and
  configurational terms (~0.1–0.3 eV) are unlikely to change the sign. The calculation gives the reference the
  Heenen group asked for, but it will probably confirm the current picture.
- Donor loss (N → ½N₂) gains about 1.1–1.35 eV per N from gas entropy alone. This is the test most likely to
  change the conclusion, so it gets equal priority with the free energies.
- Kinetics. A better prefactor moves the threshold by only ~0.25 eV per decade. NEB and Vineyard are needed only if
  the barrier comes out near the threshold.

## R References first (feedback, 2026-12-01: the first and most important step)
Every ΔG below is a difference against a reference: bulk Co, the empty site, N₂ and NH₃. An error in a reference
goes straight into every result, so the references are settled before S1–S4.

What already stands:
- E_f is converged in cutoff and k mesh: 60/480 Ry and 5×5×1 k change it by ≤ 0.012 eV (`data/dft_convergence.md`).
- Bulk Co (hcp, PBE-D3): 1.60 μB/atom (3.19 μB per 2-atom cell, `dft/runs/bulk/Co/relax.out`).
- D3 share of E_f: +0.16 eV (Co-N3C:DV) and +0.15 eV (Co-N2OC:DV:NONC).
  - Source: the "DFT-D3 Dispersion" lines of the `scf.out` files and of the bulk `relax.out`.
  - Bulk Co gains more from D3 per atom than Co in the site does, so D3 makes E_f less negative.
- Bulk Co lattice: a = 2.472 Å, c = 3.999 Å. This is 1.4 % and 1.7 % below the experimental 2.507 and 4.069 Å
  (literature values, to be checked). D3 is the likely cause.

R1 Reference structures:
- a. S0 (below, running): the Co sites, the empty sites, and bulk hcp and fcc Co at tight settings.
- b. Is "Co removed, then relaxed" the lowest empty site?
  - Search reconstructions: xTB starts locally (rattled, N–N or C–C bond formed across the hole), then DFT for the
    best 2–3.
  - Spin: Block 4 tested only the Co sites, so single points from other starting moments are needed (as in
    `make_inputs.py spin`).
  - A lower empty site makes E_f less negative.
- c. Gas molecules in the same box with the same settings: N₂ and NH₃ (new), H₂ and H₂O (existing), each with its
  frequencies. HCN later, if S2 needs it.
- d. Other places Co can end up during pyrolysis: Co carbides (Co₂C, Co₃C) and nitrides (Co₄N, Co₃N) against Co
  metal. Check the literature and Materials Project first; compute only what could lie below Co metal.

R2 Reference values (how good the method is):
- a. Bulk Co against experiment: lattice, moment, the hcp–fcc energy, and the cohesive energy (needs a free Co
  atom). Repeat with and without D3.
- b. Gas phase against experiment: the reaction energy of N₂ + 3 H₂ → 2 NH₃ (ZPE included) against the
  NIST-JANAF enthalpies. If PBE is off, correct μ_N the standard way and document it.
- c. The method ladder below: E_f and the N-loss energy at PBE-D3, PBE+U-D3 and HSE06-D3, plus PBE without D3.
  This gives the spread across methods.
- d. Cell size: E_f in the 9×9 cell. Only dG_H was checked there, and E_f is still missing.
- e. Literature: our Co-N4:DV E_f (−2.43 eV) against published DFT values, and the method comparison in the
  Vijay 2020 SI (RPBE+U against HSE06).
- f. Ask the Heenen group: would an all-electron check of the reference energies (FHI-aims) be possible?

### R0 Benchmarks with experimental values (user, 2026-12-01): run the ladder here first
Each rung (PBE-D3, PBE without D3, PBE+U-D3 at several U, HSE06-D3) is tested on small systems that have measured
values and cover the parts of our ΔGs. The method and the U for the sites are chosen from this error table, not
picked beforehand. The cells are small (molecules at Γ, cells of 1–4 atoms), so the cost is low, even for HSE.

| part of ΔG | benchmark | experimental quantity (value, source; rows in `data/benchmark_exp.csv`) |
|---|---|---|
| Co metal reference, μ_Co | hcp and fcc Co | hcp a, c 2.5074, 4.0699 Å and fcc a 3.5442 Å at 293 K (Taylor & Floyd 1950); moment 1.72 μB, 0 K, spin + orbital (Pauthenet 1962); ΔsubH°(0 K) 425.1 ± 2.1 kJ/mol = 4.406 eV (JANAF; E_coh = this + ZPE of the solid); hcp→fcc 700 K, 0.452 kJ/mol (JANAF); phonons: Wakabayashi et al., PRB 25, 5122 (1982) |
| μ_Co(T) from phonons | hcp/fcc Co | S°(298 K) 30.067 J/(K mol); C_p, H−H₂₉₈, −(G−H₂₉₈)/T at 1000–1300 K (JANAF, fcc above 700 K, magnetic part included; T_C 1394 K); SGTE GHSERCO |
| metal → localised Co(II), the +U/HSE mismatch | CoO (AFM-II, 4 atoms) | ΔfH°(0 K) −238.06 ± 0.4 kJ/mol (JANAF), with ATcT H₂O: Co + H₂O → CoO + H₂, ΔH(0 K) = +0.85 kJ/mol = +0.009 eV; a 4.260 Å (299 K, paramagnetic); T_N 289–292 K; moment and optical gap: primary sources not read (open) |
| μ_N, gas references | N₂, H₂, NH₃, H₂O | r_e, ω_e, fundamentals, ZPE (CCCBDB, Huber–Herzberg, Irikura 2007; H₂O/NH₃ ZPE from anharmonic force fields); ATcT 1.222: N₂ + 3 H₂ → 2 NH₃, ΔH(0 K) = 2 × (−38.562) = −77.12 kJ/mol = −0.799 eV (JANAF is 0.35 kJ/mol per NH₃ off; use ATcT) |
| Co–N bond (optional) | Co⁺–NH₃ in the gas phase | not looked up yet; charged, needs a large box |

- U: compare the linear-response U (`hp.x`) with the U that reproduces ΔfH°(CoO), as in the Materials Project fit.
  Use for the sites the U that does both well.
- The CoO row decides variants (i)/(ii) of the bulk-Co problem below: it is the same step, metal → Co(II) with
  ligands.
- Values: `data/benchmark_exp.csv` (90 rows, source, link and note per row; 2026-12-01). Spot-checked against the
  JANAF tables: CoO ΔfH° (0, 298 K), Co(g) ΔfH° (0 K), Co(cr) S°, C_p and H−H₂₉₈ at 1000 and 1300 K, NH₃ ΔfH°. All
  match. The ATcT page sits behind a bot check, so the ATcT rows are as the collection read them.
- Comparing with DFT: the experimental reaction enthalpies are at 0 K, so they include ZPE. Compare ΔE_el + ΔZPE,
  with the ZPE from our own frequencies, or the experimental ZPEs in the table for the gases. The lattice constants
  are room-temperature values, which is about 0.01 Å of thermal expansion.

**R0 stage 1 (written 2026-12-01; Curta jobs 26925834–26925868 crashed on the same `upscale` error, inputs fixed, resubmitted as jobs 26926225–26926259):** `python dft/bench.py inputs` → `dft/runs/bench/<system>/<rung>`,
35 directories, list in `dft/bench_r0.txt`. Thresholds as S0.
- Co_hcp, Co_fcc: vc-relax, rungs pbe and u1–u5_d3. The pbe_d3 rung is S0's `bulk/Co_tight`, `bulk/Co_fcc_tight`.
- Co_atom: SCF in a 15 Å box, 3 μB, Gaussian smearing (spherical atom), Martyna–Tuckerman. Rungs pbe (also stands
  for pbe_d3: D3 of one atom is zero) and u1–u5_d3. Gives E_coh.
- CoO: AFM-II (4 atoms, Co1/Co2 with opposite moments), vc-relax from a = 4.26 Å, k 8×8×8; pbe_d3, pbe, u1–u5_d3.
  `CoO/hp`: SCF at a = 4.26 Å with U = 10⁻⁸ eV, then `hp.x` (q 2×2×2) in the same job (`post.sh`, set up like
  the NiO example of hp.x).
- N₂, H₂, NH₃, H₂O: relax at Γ, 15 Å box, Martyna–Tuckerman; pbe_d3 and pbe. U does not act on them.
- `N2/hse_d3_test`: HSE06-D3 single point with the slab settings of the site runs (dipole correction, Γ). It checks
  whether QE 7.1 takes HSE + D3 + EXX with GBRV USPP.
- The first jobs also show whether the GBRV Co potential has the atomic wavefunctions that ortho-atomic projectors
  need. Stage 2 (HSE06-D3 single points at the chosen +U geometries) waits for stage 1 and the N₂ test.
- Job scripts: `submit.sh` runs a `post.sh` after pw.x, while pw.x's files are still in /dev/shm. `step.py done`
  then also needs `post.done`; `step.py pwdone` is the old check.

**R0 stage 1, first pass (pulled 2026-12-01):** 29 of 35 runs converged; S0 bulk Co (hcp, fcc) converged.
- Failed and fixed in `dft/bench.py` (resubmitted 2026-12-01 as jobs 26928209–26928215): Co_atom u1–u5 (ortho-atomic U is not implemented for
  `K_POINTS gamma` in QE 7.1; now a 1×1×1 mesh), CoO/hp (hp.x 7.1 segfaults after the D3 setup; the hp SCF now
  runs without D3, which does not enter the linear response), Co_hcp/u4_d3 (BFGS aborted in `checkallsym` after
  the a1–a2 angle drifted to 119.84°; restarted from its last cell set back to hexagonal).
- CoO/u1_d3 was still running after 2 h with the SCF stuck near 3×10⁻⁴ Ry (`scf_must_converge = .false.`, so its
  ionic steps use unconverged forces): check before using it.
- ASE's espresso reader aborts on QE 7.1 +U outputs (`HUBBARD OCCUPATIONS` block); `bench.final()` cuts that block
  first.
- N2/hse_d3_test ran: HSE06 with D3 (3-body terms, as in the PBE runs) and EXX with the GBRV ultrasoft
  potentials work in QE 7.1 (2 min on 4 cores).
- Results: `python dft/bench.py stage1` → `data/bench_stage1.csv` (electronic energies; gas ZPE taken out of the
  experimental 0 K enthalpies; lattice constants against room-temperature values). Missing until the resubmitted
  jobs end: Co atom at +U (cohesive energy), hcp u4, CoO u1, the hp.x U.
  - Co metal, lattice: PBE-D3 1.4–1.8 % short (a, c of hcp; fcc a), PBE 0.6–1.0 % short. D3 overbinds the metal.
  - Co metal, fcc − hcp (exp +4.7 meV, transition enthalpy at 700 K): PBE-D3 +19, PBE +17, U = 1 +3.0, U = 2 −39,
    U = 3 −130, U = 5 +46 meV/Co. +U on the metal is not usable (order inverted at U = 2–3, magnetic state
    switching); the metal stays at GGA, or μ_Co comes from experiment (variant iv).
  - Co cohesive energy: PBE 5.48, PBE-D3 5.86 eV against 4.41 eV (ΔsubH at 0 K; the solid ZPE adds a few
    hundredths). Part of the gap is the atom: spherical, smeared occupations, not the 4F ground state. Needs an
    integer-occupation atom before the number means anything.
  - Co + H2O → CoO + H2 (exp electronic +0.31 eV): PBE-D3 +1.20, PBE +1.27, U = 2 +0.75, U = 3 +0.50,
    U = 5 −0.02 eV. +U on the same Co in metal and oxide reaches experiment at U ≈ 3.7 (linear between U = 3 and 5; U = 4 hcp still running), by error
    cancellation, since the metal itself is wrong at +U. The mixed scheme (metal at GGA, oxide at +U) needs a
    common energy reference and is not covered by this table.
  - CoO lattice: +U rungs 4.258–4.259 Å (exp 4.260 at 299 K). PBE 4.192 Å. PBE-D3 4.259 Å, but its vc-relax
    hardly moved the cell (volume −0.1 % from the experimental start, energy up at step 2) while PBE shrank it by
    4.7 %: probably a different electronic state. To check: PBE-D3 single point at the PBE cell.
    Correction: the CoO "a" values are volume equivalents, (2V)^(1/3). Every rung ends rhombohedrally distorted
    (AFM-II cell angle PBE 29.5°, PBE-D3 30.4°, U = 3 30.9°; cubic 33.6°), with similar Co moments for PBE and PBE-D3
    (±2.36 and ±2.39 μB in QE's small sphere). Experimental CoO is nearly cubic: the distortion is to be compared
    before the lattice agreement counts.
  - N2 + 3 H2 → 2 NH3 (exp electronic −1.69 eV): PBE-D3 −2.12, PBE −2.09 eV, 0.2 eV per NH3 too exothermic.
    This enters the donor-loss μ_N of S2.
  - Molecular bonds are 0.010–0.022 Å longer than experiment (H2 0.762 vs 0.741 Å, rOH 0.980 vs 0.958 Å, rNH
    1.027 vs 1.012 Å, N2 1.108 vs 1.098 Å). Suspect: the GBRV H pseudopotential (h_pbe_v1.4) or ecutwfc 40 Ry.
    To check with a cutoff series and another H potential before the gas references are used. PBE itself also
    lengthens these bonds; how much needs an all-electron PBE reference (not looked up yet).

**R0 stage-1 checks (submitted 2026-12-01 as jobs 26928680–26928695):** `python dft/bench.py checks` →
`dft/runs/bench/check/`, 14 directories listed in `dft/bench_checks.txt`. Each is its stage-1 input with one change.
- Cutoff series, PBE relax of N2, H2, NH3, H2O at 40/400, 60/480 and 80/640 Ry (stage 1: 40/200). 40/400 changes
  only the density cutoff. 8 cores, 10 GB. If the bonds stay long at 80/640, the cutoff is not the cause, and the
  next step is the all-electron PBE comparison (functional vs GBRV H potential), then another H potential.
- `CoO_pbe_d3_from_pbe`: PBE-D3 vc-relax from the final PBE cell. Its first SCF is the single point; its end
  tells whether PBE-D3 has a lower minimum near the PBE volume (two minima) or the stage-1 run stopped early.
- `Co_atom_fixed`: PBE atom, `occupations = 'fixed'`, tot_magnetization 3, nosym, box 15.0 × 15.5 × 16.0 Å, so the
  d shell can break spherical symmetry. If it is lower than the smeared atom, it replaces it in the cohesive
  energy (and the +U atoms get the same treatment).

**Second pull (2026-12-01 evening):** `python dft/bench.py stage1` → `data/bench_stage1.csv` (85 rows), and
`python dft/bench.py checks_report` → `data/bench_checks.csv`.
- **Cutoff:** not the cause. From 40/200 to 80/640 Ry the bonds change by ≤ 0.0002 Å, the angles by ≤ 0.03°, and
  N2 + 3 H2 → 2 NH3 by 0.002 eV. 40/200 is converged for the gas references. The excess bond lengths (N2 +0.010,
  NH +0.015, H2 +0.020, OH +0.022 Å) come from PBE itself or from the GBRV H potential. To separate them: an
  all-electron PBE reference, or a second H potential (pslibrary or SSSP; is one already on Curta?).
- **CoO, two PBE-D3 minima.**
  - From the PBE cell, PBE-D3 relaxes to 36.23 Å³ per 2 CoO (α 28.97°), 0.036 eV per 2 CoO *above* the stage-1
    end (38.62 Å³, α 30.42°). Moments are the same (±2.35 against ±2.39 μB; absolute 5.06 against 5.15 μB).
  - So the stage-1 run did not stop early: there are at least two minima with the same spin order (different
    orbital order or distortion), 18 meV per CoO apart. That is small against the 0.9 eV error of PBE-D3 in the
    oxidation energy.
  - PBE may also have a lower minimum at the larger volume; not tested (PBE CoO is not a candidate rung).
- **hp.x:** U(Co 3d) = 6.55 eV for both Co (one-shot linear response, ortho-atomic projectors, 2×2×2 q, PBE without
  D3 at the cubic experimental cell; `CoO/hp/pw.Hubbard_parameters.dat`).
  - hp.x 7.1 writes the table there, not to hp.out; `sync.sh pull` now fetches it.
  - This is above the tested 1–5 eV. At U = 5, Co + H2O → CoO + H2 is already −0.02 eV (exp +0.31), so 6.55 eV
    would overshoot further if the metal also gets U. This is a one-shot value, not self-consistent.
- **hcp u4 (restart):** done. c/a 1.758 (exp 1.623), moment 2.06 μB, E(fcc) − E(hcp) −83 meV/Co. Another magnetic
  state, which confirms: no U on the metal.
- **CoO/u1_d3:** converged after all (no unconverged SCF in the output). a 4.255 Å, Co + H2O → CoO + H2 +0.87 eV.
- **Co atom +U reruns (26928209–26928213):** OUT_OF_MEMORY at 4 GB within a minute (Γ through the k-point code).
  They need more memory.
- **`Co_atom_fixed`:** still running, and not converging. After 512 SCF iterations the accuracy oscillates at
  0.01–0.03 Ry: fixed occupations in a nearly degenerate d shell slosh. It will end unconverged at
  `electron_maxstep` 600. Next try: tiny Gaussian smearing (≈ 0.001 Ry) in the orthorhombic box, or
  `occupations = 'from_input'`.

**Co atom fixes (written 2026-12-01 evening, submitted as jobs 26929371–26929377):**
- +U atom (`Co_atom/u1_d3`–`u5_d3`): `resources` now `MEM=8G`, 4 h (`RES_ATOM_U` in `dft/bench.py`). pw.x
  estimates 5.16 GB (Γ through the k-point code, complex wavefunctions), against 2.79 GB for the Γ-only PBE atom.
  The dirs are unchanged otherwise; `submit.sh` resubmits them because `step.py done` fails.
- Small-smearing atom checks: `check/Co_atom_g002` and `check/Co_atom_g0005` (`dft/bench.py checks`, now 16 dirs
  in `dft/bench_checks.txt`). As `Co_atom/pbe`, but Gaussian 0.002 and 0.0005 Ry, box 15.0 × 15.5 × 16.0 Å.
  Resources: 5 GB (pw.x estimate 3.11 GB), 3 h.
- `checks_report` now compares every atom at σ → 0: E₀ = F + TS/2 (Gaussian), F alone for fixed occupations. It
  also gives the last SCF accuracy and the cohesive energy per atom variant.
- Found while doing this:
  - The stage-1 PBE atom (0.01 Ry) has −TS = −0.228 eV, so E₀ − F = +0.114 eV (`data/bench_checks.csv`). The
    stage-1 cohesive energy (`bench.py stage1`) uses F, so at σ → 0 it would be 0.11 eV larger still (PBE 5.59
    against 5.48 eV/Co).
  - The stage-1 PBE atom also stopped at `electron_maxstep` 600 with accuracy 3.6·10⁻⁵ Ry (≈ 0.5 meV).
    QE prints "convergence has been achieved" there because `scf_must_converge = .false.`. The energy is good to
    below 1 meV.
- What the σ series tells: if E₀ stays at the stage-1 value, the atom stays spherical (fractional d occupations).
  Then the remaining overbinding comes from that, and `occupations = 'from_input'` with integer d occupations is
  the next step. If E₀ drops, the small smearing let the d shell break symmetry.
- Literature (`paper/method_validation_lit.md`, 2026-12-01):
  - Philipsen & Baerends, PRB 54, 5326 (1996), read in full: in GGA the nonspherical atom lowers Co by up to
    0.7 eV, while fractional occupations have a negligible effect. So the σ series alone will not fix the
    cohesive energy unless the density breaks symmetry; plan an integer, symmetry-lowered atom next.
  - All-electron PBE (PBE reply, PRL 80, 891 (1998), Table I) overestimates H₂ by 0.009 Å and N₂ by 0.006 Å.
    Ours: +0.020 and +0.0105 Å, so about 0.011 and 0.004 Å come from elsewhere, most likely the GBRV potentials.

**Symmetry-broken Co atom by U ramp (written 2026-12-01, submitted as jobs 26929707 d2 and 26929708 d3):** `check/Co_atom_ramp_d2` and
`check/Co_atom_ramp_d3` (`dft/bench.py checks`, now 18 dirs). The method follows Meredig et al., PRB 82, 195128 (2010).
- Stage 1 (`relax.in`): PBE+U 4 eV on Co 3d with `atomic` projectors (ortho-atomic aborts at Γ in 7.1), Gaussian
  0.0005 Ry, box 15.0 × 15.5 × 16.0 Å.
  - `starting_ns_eigenvalue` seeds the minority 3d occupation matrix with 2 (d2, 3d⁷4s²-like) or 3 (d3,
    3d⁸4s¹-like) occupied orbitals; majority all 1.
  - conv_thr 10⁻⁶, at most 300 iterations: it only has to give a nonspherical density.
- Stage 2 (`post.sh` → `stage2.out`): `Co_atom_g0005` with `startingpot = 'file'`, i.e. plain PBE from the
  broken-symmetry density, max_seconds 5400. Same settings as `Co_atom_g0005` (spherical start), so the energy
  difference is the symmetry breaking. Aufbau in stage 2 decides between d2 and d3; take the lower.
- Resources: 4 tasks, 5 GB, 4 h. Not tested locally (no pw.x on the laptop); input errors would show within
  minutes.
- `checks_report` reads the ramp atoms from `stage2.out` (E₀, SCF accuracy, cohesive energy). This was
  mock-tested on a copy of the stage-1 output.
- Expected: up to 0.7 eV lower than the spherical atom (Philipsen & Baerends), which would bring the PBE cohesive
  energy from 5.59 toward about 4.9 eV/Co.
- Result (status 2026-12-01 night, from `grep` on Curta, not yet pulled or run through `checks_report`):
  - Both jobs done in 32–41 min. Stage 1 converged in 44–59 iterations; both seeds gave the same +U state.
  - Stage 2: d3 ends at the `Co_atom_g0005` energy (−298.11013 Ry, Δ = −0.004 meV); d2 is 3.4 meV higher.
  - `Co_atom_g0005` (Gaussian 0.0005 Ry, orthorhombic box) has TS = 0 and is 0.32 eV below the stage-1 atom F
    (0.44 eV below its E₀). The small σ and the lower box symmetry already give the integer atom; the ramp found
    no lower state.
  - PBE cohesive energy with this atom: 5.477 − 0.324 = 5.15 eV/Co (exp 4.41), so +0.75 eV remains.
  - Pulled and confirmed by `checks_report` (`data/bench_checks.csv`): E_coh 5.153 (g0005, ramp d3) and 5.156
    (ramp d2) eV/Co, +0.747 eV vs ΔsubH(0 K) = 4.406. `Co_atom_g0005` is the PBE atom reference from now on.
  - `Co_atom_fixed` (last SCF accuracy 0.9 eV) and `Co_atom_g002` (1.5e-5 eV, fractional state 0.47 eV above
    g0005) are flagged as not converged.
  - Literature check (12-01 night, `method_validation_lit.md`): PAW PBE gives 5.07 vs exp 4.47 eV/Co (Jana et al.
    2018, Table 3, full text). Ours is 0.08 eV higher. Against 4.47 the errors are +0.68 (ours) and +0.60 (theirs),
    so the residual is mostly PBE, not the setup. Our 4.406 is ΔsubH(0 K) with the bulk ZPE in it; for static
    E_coh use 4.45–4.47. The ~0.6 eV metal-reference error enters E_f against bulk Co and needs a decision in the
    ladder (e.g. HSE does not help for the metal; Janthon 2014, abstract).

**R0 stage 1b: harmonic ab initio thermodynamics on the benchmarks (code written 2026-12-01, inputs wait for
stage 1).** It tests what S1/S2 do on the sites (harmonic F_vib, ideal-gas μ(T, p)) against measured G(T), so the
error of the harmonic layer at 1000–1300 K is known before it is used.
- `python dft/bench.py phonons <rung>` writes the inputs from the finished stage-1 runs of that rung (same input
  settings, stage-1 geometry); list in `dft/bench_r0b_<rung>.txt`.
  - N₂, H₂, NH₃, H₂O → `<mol>/vib_<rung>`: central differences ±0.01 Å, 12–24 SCFs in one job (`post.sh` loop,
    restarted from the previous density). Then ideal gas + rigid rotor + harmonic oscillator at 1 bar.
  - Co hcp (4×4×2), Co fcc (4×4×4 primitive), CoO AFM-II (2×2×2): phonopy, 32–64 atoms, k mesh scaled down,
    one SCF job per displacement (with symmetry: 1, 1 and 2 displacements). CoO keeps Co1/Co2 apart via the
    magnetic moments. PBE CoO is close to metallic, so CoO phonons go with the chosen +U rung. U does not act on
    the molecules, so +U rungs take them from pbe_d3.
- `python dft/bench.py thermo <rung>` → `data/bench_thermo_<rung>.csv`. It compares:
  - Δ_rG(T) of N₂ + 3 H₂ → 2 NH₃ and of Co + H₂O → CoO + H₂, 0–1500 K, against NIST-JANAF Δ_fG(T). The JANAF
    tables are cached in `data/janaf/`, which is git-ignored and fetched on demand.
  - S, C_v (against C_p) and H − H₂₉₈ of Co against JANAF (hcp below 700 K, fcc above).
  - The hcp→fcc temperature (700 K).
  - Harmonic frequencies and ZPE of the molecules (`data/benchmark_exp.csv`).
- Not in the harmonic model, so the comparison shows how large each is: thermal expansion, the electronic and
  magnetic entropy of Co (JANAF's C_p rises to 48.7 J/(K mol) at 1300 K, near T_C = 1394 K, against 3R ≈ 25
  harmonic), and anharmonicity. The size of the magnetic gap decides whether μ_Co(T) must come from JANAF/SGTE
  rather than from phonons. That is variant (iv) of the bulk-Co problem: an experimental μ_Co(T) on top of the DFT
  energy at 0 K.
- Tested 2026-12-01 on a mock run (pw.x replaced by xTB for the molecules and EMT for the solids). Every step
  runs. The finite-difference frequencies match ASE `Vibrations` to < 0.2 cm⁻¹, and the JANAF side reproduces
  the reaction enthalpies at 0 K (−0.806 and +0.009 eV).
- Cost (estimate): molecules ~1 h on 4 cores each; Co/CoO supercells 4 SCFs per rung, 1–3 h each on 16 cores.
  Check `seff` after the first one.

### Method (decided 2026-12-03, user): PBE-D3 for structures and frequencies, HSE06-D3 single points
Replaces the +U scheme of 2026-12-01 (kept below for its notes on HSE and the bulk-Co reference).
- All relaxations (S0, S2 products, S3 endpoint, bulk Co, gas molecules) and all frequencies (S1, R0 stage 1b) at
  PBE-D3. No +U.
- HSE06-D3 single points at the PBE-D3 geometries, for every structure in each ΔG; vibrational terms from PBE-D3:
  ΔG_f(T) = E_f(HSE06-D3//PBE-D3) + ΔF_vib(PBE-D3) − [μ_Co(T) − E_bulk] (superseded 2026-12-04 for reactions
  with bulk Co: see "Bulk-Co reference" below).
  - Technical points as below: Γ only with Fock q mesh 1×1×1, k correction now from PBE-D3 (E(3×3×1) − E(Γ)),
    D3 parameters for HSE in QE 7.1 to check, time one SCF first.
- Next benchmark, R0 stage 2: HSE06-D3 single points at the PBE-D3 geometries of the R0 systems (Co hcp and fcc,
  Co atom, CoO, N2, H2, NH3, H2O) → error table HSE06-D3//PBE-D3 against experiment, beside stage 1.
- The +U rungs of R0 stage 1 and the hp.x U(Co) = 6.55 eV stay as a record; they are not used further.
- μ_Co(T) (decided 2026-12-03, user): mixed route, DFT at 0 K and JANAF for the temperature dependence:
  μ_Co(T) = E_static(hcp Co, same method as the site) + ZPE(hcp, PBE-D3 phonons, 0.040 eV) + [G(T) − H(0 K)]_JANAF
  (Co-002: hcp below 700 K, fcc above; H₂₉₈ − H(0) = 4.771 kJ/mol). `dft/mu_co.py` → `data/mu_co_janaf.csv`. The
  harmonic PBE-D3 route lies 0.057 / 0.091 eV higher at 1000 / 1300 K (lattice, magnetic, electronic terms;
  `data/co_mag_el_estimate.csv`, `paper/metal_highT_lit.md`). The site side keeps its own harmonic phonons,
  Fermi–Dirac F_el and spin entropy (S1).
- D3 with HSE in QE 7.1 (checked in the source, 2026-12-03): `PW/src/input.f90` passes `get_dft_short()` through
  `dftd3_xc` (`dft-d3/dftd3_qe.f90`), which maps 'hse' to 'hse06'; `dft-d3/core.f90` has D3(BJ) HSE06 parameters
  (s6 1, a1 0.383, s8 2.310, a2 5.685). The parameters are set once per run, so the PBE SCF that pw.x runs before
  the EXX loop also carries HSE06-D3 parameters: its "!" energy is not a PBE-D3 energy.
- Bulk-Co reference (decided 2026-12-04, user: "PBE-D3 + JANAF"): every reaction that contains bulk Co is
  computed at PBE-D3 throughout, with μ_Co(T) from PBE-D3 hcp Co + JANAF as above:
  ΔG_f(T) = E_f(PBE-D3) + ΔF_vib(PBE-D3) − [μ_Co(T) − E_bulk(PBE-D3)].
  HSE06-D3//PBE-D3 single points are used only where bulk Co does not enter: N loss (S2, site → site−N + gas),
  spin-state order, Co-escape endpoints and barriers without bulk Co (S3), and differences between sites against
  gas references. Reason: HSE06-D3 puts fcc Co 125–246 meV/Co below hcp in every R0 test (q = k, degauss 0.02,
  fixed moments; PBE-D3 +21) and has several fcc SCF solutions (`data/hse_probe_diag.csv`), as the literature
  reports for ferromagnetic Co (`paper/method_validation_lit.md`). Consequence for R0 stage 2: the HSE06 Co atom and
  CoO rows are no longer needed for μ_Co (optional as a check of Co(II)); the SG15 gas rows (N₂, H₂, NH₃, H₂O)
  stay, because S2 uses them.

#### Earlier scheme (2026-12-01, superseded 2026-12-03): GGA+U for structures and frequencies, HSE06 final energies
This is the scheme Vijay et al. 2020 used (RPBE+U against HSE06). Their U and their metal reference are in the SI,
which is not read yet.
- Steps:
  1. PBE-D3 baseline: S0, running. It also gives the start geometries for step 3.
  2. U for Co by linear response (`hp.x`, QE 7.1, ortho-atomic projectors) on both sites. Use one common U for every
     Co structure, because E_f needs the same Hamiltonian on both sides. Sensitivity: U ± 1 eV.
  3. PBE+U-D3 relaxations of every structure that contains Co: both sites, bulk Co, and the S2 products with Co.
     U acts only on Co, so the empty sites and the gas molecules keep their S0/PBE geometries. Spin states again
     at +U, because U favours high spin (as Block 4, but at +U).
  4. S1 frequencies at the +U geometries.
  5. HSE06-D3 single points at the +U geometries, for every structure in each ΔG.
     - Γ only, with the Fock q mesh 1×1×1 (the 6×6 Γ point contains graphene's K point). Add a k correction from
       PBE+U: E(3×3×1) − E(Γ).
     - Time one SCF first, before submitting the rest.
     - Check on Curta whether QE 7.1 has D3 parameters for HSE.
- Problem, the bulk Co reference:
  - +U is meant for localised d electrons, not for a metal.
  - HSE06 overestimates the moments of ferromagnetic metals: Fe +29 %, Ni +61 % (Gao et al. 2016, Table I, full
    text); fcc Co 1.85 vs exp 1.71 μB (Jana, Patra & Samal, arXiv:1802.05185, Table V). Paier 2006/2007 do not
    support it (abstracts only; 2006 tests HSE03/PBE0). Lit-check 2026-12-08, `paper/method_validation_lit.md`.
  - Either way, E_f against bulk Co mixes a good description (Co in the site) with a poor one (Co metal).
  - Variants to report:
    - (i) the same method on both sides;
    - (ii) +U/HSE in the site, PBE for bulk Co, with a mixing correction as in Materials Project (Jain et al. 2011,
      to be checked);
    - (iii) the site differences only, where the bulk reference cancels.
  - The conclusion "stable against Co metal" holds as long as the spread stays well below the margin of
    1.6–2.7 eV.
- No such problem for N loss (S2): bulk Co does not enter site → site−N + ½N₂, and HSE describes N₂ better than
  PBE. The ladder fits S2 best.

Cost: everything in R except the 9×9 cell and the HSE single points is small. That means Γ molecules, small bulk cells, single points at
the S0 geometries, and xTB run locally.

## S0 Prerequisite: consistent geometries (Curta) — part R1a
- The finished relaxations used Γ only. Their energies come from 3×3×1 k SCFs.
  - At 3×3×1, the largest residual force is 0.018–0.023 Ry/bohr (the `scf.out` files of both bare sites and both
    empty sites). That is too large for finite differences.
- Re-relax at 3×3×1 k with `forc_conv_thr` 1e-4 Ry/bohr and `conv_thr` 1e-10 Ry.
  - Structures: the two bare Co sites, the two empty sites (`_ref/site_N3C_DV`, `_ref/site_N2OC_DV_NONC`), and bulk
    Co.
  - Start from the current geometries. Spin: the screen state is the lowest for both bare sites (`data/dft_spin.md`).
- Cost: 4 site jobs, each ~10–15 BFGS steps at ~11 min per step, with 16 cores and 6 h. Bulk Co is small.
- Side result: E_f at consistent geometries. Report the change against `data/stability_graphene.csv`.
- **Status (2026-12-01): jobs 26924956–26924961 crashed at the input read (`upscale = 10` written into `&ELECTRONS`; it is an `&IONS` key). Fixed in `make_inputs.tighten()` and in the written inputs; resubmitted as jobs 26926260–26926265.** In order: Co_fcc_tight, Co_tight,
  Co-N2OC tight_bare, Co-N3C tight_bare, site_N2OC_tight, site_N3C_tight. After they end: `bash dft/sync.sh pull`,
  then check the largest |F| at 3×3×1.
  - `python dft/make_inputs.py tight` writes 6 directories, listed in `dft/stability_s0.txt`:
    - `<site>/tight_bare` and `_ref/<site>_tight`: from their `scf.in`. Only calculation, `forc_conv_thr` 1e-4,
      `etot_conv_thr` 1e-5, `conv_thr` 1e-10 and `upscale` 10 change. 24 cores, 24 GB, 6 h.
    - `bulk/Co_tight`: hcp from the vc-relaxed cell. `bulk/Co_fcc_tight`: fcc, the phase above ~420 °C. Both
      vc-relax with `press_conv_thr` 0.1; 4 cores, 2 h.
  - Every directory has the `gamma_only` marker: no separate SCF, the energy is the last one in `relax.out`.
  - Submit: `bash dft/push_submit.sh -n $(cat dft/stability_s0.txt)`, then the same without `-n`.

## S1 Harmonic free energies (Curta)
- Status 2026-12-04: submitted 14:40 (jobs 26954639–46). `dft/s1_fd.py inputs` → 8 run dirs (`dft/stability_s1.txt`):
  `Co-N3C_DV/fd_bare_{1,2}`, `Co-N2OC_DV_NONC/fd_bare_{1,2}` (15 displacements each), `_ref/site_N3C_DV_fd_{1,2}`,
  `_ref/site_N2OC_DV_NONC_fd_{1,2}` (12 each). S0 geometries (Co-N3C: `accepted.extxyz`), S0 input cell and
  settings (PBE-D3, 3×3×1 k, conv_thr 1e-10); each job repeats the equilibrium SCF, then loops over its
  displacements (`post.sh`, restart from the density in /dev/shm). 24 cores, 24 GB, 6 h per job; estimate
  13–16 SCFs × 11–18 min (S0 step times) → 2.5–5 h per job, ~700 core-h in total.
  - Analysis must check that the equilibrium energy and moment agree across the two chunks and with S0 (Co-N3C has a
    soft fractional moment, −0.5 to −0.63 μB/cell in S0).
  - Analysis written (2026-12-04): `dft/s1_fd.py analyse` → `data/stability_s1_checks.csv` (equilibrium E/moment per
    chunk vs S0, displacement moments vs equilibrium, flag > 0.05 μB), `data/stability_s1_modes.csv` (imaginary and
    < 81 cm⁻¹ modes flagged), `data/stability_free_energy.csv` (E_f, ΔF_vib, μ_Co − E_bulk from JANAF, ΔG_f, optional
    ΔF_el at 700/1000/1300 K). `selftest`: the partial Hessian with all atoms displaced equals `bench.hessian_modes`
    (N₂, NH₃). E_f at S0 (PBE-D3, vs hcp Co): Co-N3C:DV −2.694 eV, Co-N2OC:DV:NONC −1.572 eV (bare protocol
    −2.667 / −1.572).
  - Pulled 2026-12-05: empty sites complete (no imaginary modes, ZPE 0.567 / 0.542 eV), equilibrium SCFs reproduce
    S0 (< 1 μeV), no spin flags. Co sites timed out at 6 h (Co-N3C 15, Co-N2OC 4 of 30 displacements missing;
    Co-site SCFs 20–27 min, Co-N3C equilibrium SCF from scratch up to 4.2 h). Restart: Co-N3C 12 h / 10 h.
  - Done 2026-12-06. Co-N2OC complete 12-05. Co-N3C fd_bare_1 restart started from atomic densities and fell into a
    second spin state (−1.17 μB, +85 meV); fixed with `s1_fd.py fix` (fd_bare_3: tot_magnetization 0.62 equilibrium,
    free SCF with |m| guard, displacements from that density, not chained). All 15 Co-site modes real, lowest
    97 cm⁻¹ (Co-N3C) / 128 cm⁻¹ (Co-N2OC); ZPE 0.643 / 0.621 eV. ΔG_f incl. ΔF_el (`data/stability_free_energy.csv`):
    Co-N3C −2.60 / −2.57 eV, Co-N2OC −1.38 / −1.30 eV at 1000 / 1300 K. Far below −0.3 eV, so the configurational
    term does not change the sign. Configurational term (12-08, `s1_fd.py conf` → `data/stability_s1_conf.csv`):
    equilibrium vacant fraction ≤ 1e-5 (Co-N2OC, 1300 K; Co-N3C ≤ 1e-9.9); at 99.9 % occupancy ΔG stays ≤ −0.53 eV
    (Co-N2OC, 1300 K) and ≤ −1.79 eV (Co-N3C). Second-shell check on Co-N3C: inputs ready 12-08
    (`s1_fd.py shell2_inputs`, `dft/stability_s1_shell2.txt`, 7 jobs, ~950 core-h), waits for Curta.
- Partial-Hessian finite differences with central steps of ±0.01 Å.
  - Displaced atoms: Co and its 4 donors (15 dof) in the Co sites; the 4 donors (12 dof) in the empty sites.
  - Number of SCFs: 2 × 30 + 2 × 24 = 108.
  - One job loops over its displacements. It restarts from the converged density
    (`startingpot`/`startingwfc = 'file'`).
- Cost: ~10 min per SCF at 24 cores, ~18 h in total (~430 core-h), spread over 4–5 jobs.
- Convergence check, on Co-N3C:DV only: add the second shell (the C neighbours of the donors), ~96 more SCFs.
  - Accept the first-shell result if ΔF_vib changes by less than 0.05 eV at 1000 °C.
  - Result (12-09, `data/stability_s1_shell2.csv`): +0.13 / +0.17 eV at 1000 / 1300 K, not accepted. ΔG_f(Co-N3C)
    −2.47 / −2.40 eV with ΔF_el; no sign change, so no third shell. ΔF_vib carries ~±0.2 eV.
- Bulk Co: phonopy with an hcp 4×4×2 supercell (64 atoms), 2 displacements.
  - Cross-check μ_Co(T) against tabulated Gibbs energies of Co. These include hcp → fcc (~420 °C) and magnetism
    (T_C ~1115 °C), which the harmonic hcp model misses. The source still needs to be checked (e.g. SGTE unary data).
- Result: ΔG_f(T) = E_f + ΔF_vib(T) − [μ_Co(T) − E_bulk]. Add the configurational term kT ln(θ/(1−θ)) for dilute
  sites; it matters only if ΔG_f ≳ −0.3 eV.
  - Output file: `data/stability_free_energy.csv`, T = 0–1300 K.

## S2 Donor loss vs μ_N (Curta, can run alongside S1)
- Reaction: site → site−N + ½N₂. Compute ΔG(T, Δμ_N) over a μ_N range, Reuter–Scheffler style.
  - Lower end: N₂ at 1 bar (inert pyrolysis). Upper end: an NH₃/H₂ atmosphere.
- New structures:
  - Each symmetry-inequivalent N donor removed: 3 N in Co-N3C:DV, 2 N in Co-N2OC:DV:NONC.
  - The same removals on the empty sites, to test whether Co holds its N.
  - Total: ~10 relaxations through the existing pipeline (`make_inputs.py` → `step.py`), plus N₂ and NH₃ in a box.
- Frequencies only for products whose ΔG lands within 0.5 eV of zero.
- O loss (as CO/H₂O) consumes C or H and needs its own references. Leave it for later.
- Status 2026-12-04: stage A submitted 14:45 (jobs 26954841–50). `dft/s2_nloss.py inputs` → 10 dirs
  (`dft/stability_s2.txt`): `Co-N3C_DV/nloss_{31,50,40}`, `_ref/site_N3C_DV_nloss_{31,50,40}`,
  `Co-N2OC_DV_NONC/nloss_{50,41}`, `_ref/site_N2OC_DV_NONC_nloss_{50,41}` (suffix = removed N, 0-based S0 index).
  - Stage A = the protocol of the `bare` runs: Gamma relaxation (forc 1e-3 Ry/bohr, conv_thr 1e-7), then the 3×3×1
    SCF (submit.sh). Start: S0 geometry without the N; other settings from the S0 input (starting moments included).
    16 cores, 20 GB, 6 h each (bare runs: relax 23–35 min, SCF 18–36 min).
  - Screening: ΔE_A = E_scf(site−N) + ½E(N₂) − E_scf(bare site), both on the same protocol (the S0 3×3×1 tight
    relaxation lowered the bare-protocol energies by 39–66 meV, so mixing protocols would bias ΔE).
  - Stage B, only for products with ΔG within 0.5 eV of zero: 3×3×1 relaxation with the S0 thresholds from the
    stage-A geometry (`make_inputs.tighten`), then frequencies; HSE06-D3 single points (SG15) on site and product.
  - Spin: one start per product (S0 moments); a second spin start for products near ΔG = 0.
  - Analysis written (2026-12-04): `dft/s2_nloss.py analyse` → `data/stability_s2_nloss.csv` (ΔE_A, Δμ_N* = −ΔE_A,
    ΔΔE Co site − empty site for the same N, Co coordination/displacement, moments), `data/stability_s2_mu_n.csv`
    (Δμ_N = μ_N − ½E(N₂) at 800–1050 °C: N₂ route p 1…1e-6 bar; NH₃/H₂ route p_NH3 1…1e-6, p_H2 1/0.05 bar, with
    PBE-D3 gases and with JANAF Δ_fG(NH₃)), `data/stability_s2_dg.csv` (ΔG per product and condition). At 1000 °C:
    Δμ_N −1.28 eV (N₂ 1 bar), −2.04 (N₂ 1e-6 bar), −1.33 (NH₃ 1e-6 / H₂ 0.05 bar, JANAF). PBE-D3 NH₃ route is
    0.22 eV below the JANAF route (the R0 ΔrG error). Cross-check: N₂ route minus ½ZPE equals `data/mu_n_pressure.csv`
    within 1 meV.
  - Result 2026-12-05 (stage A, PBE-D3): ΔE_A 4.40–4.87 eV (Co-N3C), 3.13 / 4.77 eV (Co-N2OC N50 / N41), 3.15–3.83
    eV (empty sites). Co holds its N in Co-N3C (ΔΔE +1.0 to +1.7 eV); in Co-N2OC removing N50 is 0.29 eV easier
    with Co, which moves 1.16 Å into the vacancy (3 C neighbours). Lowest ΔG over 800–1050 °C, N₂ 1…1e-6 bar and
    NH₃/H₂: 1.00 eV (Co-N2OC N50, 1050 °C, N₂ 1e-6 bar). No product within 0.5 eV of zero: stage B not triggered.
    N loss as N₂ is not thermodynamically favoured for either site; open corrections (ΔF_vib of the N, Gamma
    offset, product spin, N₂ reference) are each ≲ 0.3 eV.
  - Stage B1 run for safety (user, 2026-12-05), although the rule is not met: `dft/s2_nloss.py stageb` →
    `dft/stability_s2b.txt`, the lowest-ΔG product of each Co site (Co-N2OC N50, Co-N3C N40), 3×3×1 tight
    relaxation from the stage-A geometry with the S0 moments and with the larger (hs) start. Submitted 12-05 (jobs
    26964651, 52, 55, 56). Done 12-05 (`s2_nloss.py stageb_analyse` → `data/stability_s2b.csv`): energies settled
    at the max_seconds stop, hs start gives the same state; ΔE_B1 +0.010 / +0.024 eV vs stage A, lowest ΔG 1.01 eV
    (Co-N2OC, N₂ route). S2 closed at PBE-D3: no B frequencies or HSE06-D3 needed.

## S3 Co-escape kinetics, with a decision gate (Curta)
- DFT endpoint: a Co adatom next to the empty site (the final state of the xTB escape). One relaxation plus a
  3×3×1 SCF per site.
  - `escape_end()` in `dft/make_inputs.py` already does this for Zn, Ni and Cu (`ESCAPE_SITES`).
  - An xTB escape path exists only for Co-N2OC:DV:NONC (`data/screen/xtb_neb/`). Co-N3C:DV needs one first.
- The barrier is at least the endpoint energy ΔE.
  - If ΔE > 4.7 eV (the 1000 °C threshold of 4.2 eV plus a 0.5 eV margin): Co escape is ruled out. Stop; no NEB.
  - Otherwise: run a CI-NEB (5–7 images, Γ) and the saddle-point frequencies (30 SCFs), and use the Vineyard
    prefactor.
- If S2 shows that N loss is thermodynamically favourable, the next question is its barrier (not scoped yet).
- Inputs 2026-12-06 (`dft/s3_escape.py inputs`, `dft/stability_s3.txt`): both endpoints built the same way from the
  DFT S0 geometries instead of an xTB path: empty-site S0 + Co 1.6 Å above the intact C6 hollow closest to 5 Å
  (r 5.37 Å Co-N3C, 5.34 Å Co-N2OC), Co fixed in plane; S2 stage-A protocol, two spin starts. Gates from
  Ea* = kT ln(ν t) (ν 1e13 s⁻¹) + 0.5 eV: 4.68 eV (1000 °C, 1 h), 5.03 eV (1050 °C, 5 h). Analysis
  `s3_escape.py analyse` → `data/stability_s3.csv`, `data/stability_s3_gate.csv`.
- Done 2026-12-08 (jobs 26976579–82): ΔE 6.91 eV (Co-N3C), 5.82 eV (Co-N2OC); both spin starts give the same state,
  Co 1.53–1.54 Å above the hollow, in-plane force ≤ 0.002 Ry/bohr. Above both gates: Co escape ruled out, no NEB.
- Path images for MACE (inputs 2026-12-08, user): IDPP path (12 segments) from `<site>/bare` to `esc_end`, 7 images
  per site (k = 1, 2, 3, 4, 6, 8, 10; denser near the site) as 3×3×1 SCF single points with forces
  (`dft/s3_escape.py images`, `dft/stability_s3_img.txt`, path table `data/stability_s3_path.csv`). Training frames
  and a first look at the energy along this route; not a NEB, the escape verdict stays with the gate.

## HSE06-D3 site difference: longer Co-N3C run (plan 2026-12-09, approved; inputs `hse_sites.py long`)
First pass (jobs 26988664–68, `data/stability_hse_ddef.csv`): empty sites converged; Co-N2OC stopped by max_seconds
~0.5 meV short (accepted, no rerun); Co-N3C (both starts, same free-PBE state |m| 0.45) did not converge in 12 h.
Its EXX dexx fell to 1.8·10⁻⁵ Ry by step 16, then rose ~6 % per step while the energy kept falling (~1.5 meV per
step at step 38) and the absolute moment fell 5.6 → 4.9 μB: a slow slide toward a lower-moment HSE state.
Provisional ΔΔE_f −1.32 eV (PBE-D3 same setup −1.40 eV) is an upper bound while Co-N3C keeps falling.

0. Let 26988665 / 66 run to the 12 h wall (~21:02, 12-09); pull (user's OK) and see whether the slide levels off.
   If the energy change per step is < 0.05 meV for 5 steps, take that value and skip the rerun.
1. One new run, Co-N3C only (the m117 start gives no second state), new tag `hse_sg15c` (a push skips files already
   on Curta). Same geometry and settings (SG15 80/320 Ry, Γ, HSE06-D3, MV 0.01 Ry), so the three finished runs
   stay valid for ΔΔE_f.
2. Time: 48 h (QoS `standard` allows 14 d; queue wait may be longer than for 12 h). Steps take ~12 min, so ~230 EXX
   steps. 24 cores, 80 GB (seff peak 70.5 GB). ~1150 core-h.
3. Stop cleanly: `max_seconds` in pbe.in/hse.in was copied from relax.in at input time (20400 or 41999 s, not tied to
   the wall). post.sh sets it from the time left (`squeue -h -j $SLURM_JOB_ID -o %L` minus 30 min) before each pw.x.
4. Keep the state: at the end of post.sh copy `pw.save` from /dev/shm to `/scratch/$USER/sac_hse/<dir>` (a few GB,
   large-file rule), so a follow-up job can start from the HSE wavefunctions instead of from PBE. Whether QE 7.1
   restarts an EXX loop from file (`restart_mode='restart'` or `startingwfc='file'`) is unchecked: check in the
   source on Curta (user's OK) before relying on it.
5. Acceptance: EXX converged (dexx < 10⁻⁸ Ry), or energy change < 0.05 meV per step over 5 steps with dexx falling.
   If the run ends still sliding, report ΔΔE_f as an upper bound (already enough for the site order).
6. `hse_sites.py`: per-system tag override for Co-N3C (`hse_sg15c`); `analyse` picks the lowest HSE energy per
   structure across runs, as now.

## B Benchmark of the survival test (plan 2026-12-12, user: "Yes"; Curta OK needed per action)
Why: S0–S3 say both Co sites survive, but the test has only seen sites that pass. A benchmark needs sites with a
known experimental outcome, and the failure channels the S steps left out. Order by priority; B1 decides whether
the S verdicts mean anything. Bracket numbers [n] are the references of `paper/sac_synthesis_lit.md`.

B1. Reference sites with known fate (the calibration set). Same S0 → S1 → S2 → S3 protocol (PBE-D3, 3×3×1, S0
    thresholds) on N4:DV sites that share one empty site (`_ref/site_N4_DV`, needs its S0 tight relaxation):
    - survive: Co-N4:DV (CoN₄ kept to 1100 °C in vacuum, `paper/sac_synthesis_lit.md` [11]), Fe-N4:DV (Fe–N₄ forms
      at 1000 °C [18]);
    - fail: Zn-N4:DV (most Zn leaves in ≥ 900 °C steps; Zn boils at 907 °C [1]), Cu-N4:DV (Cu NPs re-form at
      1200 °C, linked to N loss [7]); Ni-N4:DV as a middle case if the literature gives one (to look up).
    - Existing: `bare` and `H_M` (Γ protocol) for Co, Fe, Ni, Zn-N4:DV; E_f −2.43 / −2.34 / −2.75 / −2.22 eV vs bulk
      metal (`data/stability_graphene.csv`). Cu-N4:DV is new.
    - The metal sink must match the metal: bulk solid for Co, Fe, Cu, Ni (μ from JANAF as `dft/mu_co.py`); Zn vapour
      at p_Zn 1…10⁻⁶ bar (ideal gas + JANAF), since Zn(l/g) is the sink above 907 °C. With E_f vs bulk Zn alone
      (−2.22 eV) Zn-N4 would "survive", so the vapour sink and N loss (S2) are what B1 must catch.
    - Pass criterion for the method: survive and fail sites end on the right side of ΔG = 0 / the escape gate at the
      recipe conditions (800–1050 °C, N₂ 1 bar…10⁻⁶ bar, NH₃/H₂). If Zn-N4 or Cu-N4 come out stable, the test is
      missing a channel (B2–B4) before any Co verdict is quoted.
    - Cost: one site S0–S3 each, as for the Co sites; the S1 FD set only if S2/S3 do not already decide.
    - Round 1 done 12-13 (`dft/b1_analyse.py` → `data/stability_b1.csv`; S0 energies, ΔF_vib stand-in from the
      Co sites): ΔG_f at 1000 °C vs bulk metal Co −2.13, Fe −2.05, Zn −1.72, Cu −1.13 eV. All stable: the bulk sink
      alone fails the pass criterion for Zn and Cu. Zn vapour: Zn leaves below p_Zn* 2e-8 (900 °C) … 4e-6 bar
      (1100 °C). Cu needs S2. Round 2: S2 N loss on the four sites.
B2. O-donor loss for Co-N2OC:DV:NONC (deferred in S2). Reactions: site → site−O + CO (consumes a C neighbour,
    leaves a larger hole), site → site−O + ½O₂ (upper bound), and with H₂ → H₂O. References: CO and CO₂ in the box
    with frequencies (S0 gas settings), μ_O(T, p_CO) from JANAF. Same stage-A/B rule as S2. Also the empty site, to
    see whether Co holds its O. Oxygen groups on carbon usually leave below 1000 °C, so this is the likeliest
    failure channel of the N2OC motif (literature to check for C–O–metal groups).
B3. Competing motifs and N uptake. Reverse of S2 and isomers at fixed composition:
    - N uptake from NH₃ or N₂ at high μ_N: Co-N3C → Co-N4 (C donor replaced by N, C as CH₄/HCN or C(graphite)),
      Co-N2OC → Co-N3C / Co-N4 (O replaced by N);
    - rearrangements at fixed composition: N positions around the DV (pyridinic/pyrrolic), CoN₃ at SV + C elsewhere.
    - ΔG(T, μ_N, μ_C) as in S2. The question: is the target motif the sink, or only a stop on the way to Co-N4?
B4. Other Co sinks (R1d, open). Materials Project / literature for Co₂C, Co₃C, Co₃N, Co₄N vs Co + graphite / N₂
    (expect above the hull; then no calculation). Only phases below Co metal at 1000–1300 K get a DFT check.
    Done 12-12 (`dft/b4_sinks.py` → `data/stability_b4_sinks.csv`; OQMD, MP not checked: needs an API key):
    carbides are above Co + graphite (Co₂C +0.14, Co₃C +0.16 eV/Co). Nitrides: above Co metal under N₂ 1 bar
    (+0.39 to +1.39 eV/Co at 1000 °C); under 1 bar NH₃ / 0.05 bar H₂ (highest μ_N of S2) CoN and Co₂N lie
    0.05–0.09 eV/Co below Co metal. Margin to |ΔG_f| of the sites ≥ 1.21 eV (Co-N2OC, 1050 °C) and ≥ 2.35 eV
    (Co-N3C). Approximations (fitted OQMD references, no solid formation entropy) are ~0.1–0.2 eV/Co. No DFT
    needed; B4 closed.
B5. Acid leaching (post-pyrolysis step, e.g. 0.5 M H₂SO₄ [3]). Our own result: acid demetalation of Co-N2OC with H
    capping is downhill (U_diss +0.51 V, `data/stability_graphene.csv`). Define the leaching condition (pH 0,
    open circuit, O₂ present or not) and run the same demetalation ΔG for the B1 sites, so it is benchmarked too.
B6. Method spread on the survival numbers. HSE06-D3 single points (SG15, as `dft/hse_sites.py`) on ΔE_f vs the
    empty site + atom reference where bulk Co does not enter (S2 N loss, B2 O loss, S3 endpoint), and the S4 TI
    (running) for ΔF_vib. Gives an error bar on the closest ΔG (S2 1.01 eV) and on the B1 pass/fail.

Lower priority: escape into a neighbouring defect instead of intact graphene; Co leaving with its N (Co–N fragment,
volatile species); comparison with measured Co–N coordination after pyrolysis (EXAFS CN 4 → 2 at 800–1000 °C,
Wang X. 2018, secondary).

## Local work (no Curta)
- `dft/make_inputs.py`: new modes `stab_relax` (S0), `stab_fd` (S1 displacements and loop script; done as
  `dft/s1_fd.py`), `stab_nloss`
  (S2) and `stab_escape` (S3; done as `dft/s3_escape.py`).
- `dft/freq.py`: done as `dft/s1_fd.py analyse` (partial Hessian, F_vib, ΔG_f(T)) and `dft/s2_nloss.py analyse`
  (ΔE_A, Δμ_N, ΔG_Nloss); tested on the R0 gas displacements (`s1_fd.py selftest`) instead of xTB.
- Literature:
  - Done 12-01: SI of Vijay et al. 2020 read (`paper/talk_heenen.md`).
  - Done 12-08: Reuter & Scheffler 2002 checked in full text (arXiv v1; Eqs. 1–3, 14–16, 21–22, Table I). Vineyard
    1957: no legal open copy, stays bibliographic (`paper/method_validation_lit.md`).
  - Done 12-03: tabulated Co data from JANAF Co-002 (`dft/mu_co.py`).

## Order and budget
- Order: R (S0 included) → S1 + S2 in parallel → S3 → S4 only if needed. S1 starts only after R1 and R2 a–c are
  done. Then update `data/paper/` and the draft section
  "Stability during pyrolysis".
- Budget: ~25 jobs, ~2000 core-h without NEB. Size `--mem` with `seff` from an earlier graphene SCF.
