# What the PDB prior adds over a systematic enumeration

Draft, 28 Oct 2026. This is one part of the approach paper; the stage-by-stage validation of the pipeline is in
`paper/approach.md`. The question here is not whether enzyme sites make better catalysts. It is what mining the PDB
contributes to the screen, compared with enumerating every donor arrangement.

All numbers come from `python paper/open_questions.py` (about 1 min on the laptop, seeded). The tables are in
`data/paper/`, the full printout in `data/paper/report.txt`. No new calculations.

## Set-up

Every calibrated GFN2-xTB site (the filters of `screen/calibrate.py`: both relaxations converged, H on the intended
atom, metal still in its site; best H position per site) gets a label from its in-plane donor arrangement:

| Label | Meaning | Sites |
|---|---|---|
| native | the arrangement occurs for **this metal** in ≥ 5 representative PDB entries | 127 |
| foreign | it reaches ≥ 5 entries only for other metals | 204 |
| absent | it stays below 5 entries for every metal (rare or absent in the PDB) | 444 |

This is sharper than the old scan/library split. The scan placed every enzyme arrangement on every enzyme metal,
and it also contained the DFT benchmark motifs.

Comparisons are made within each metal and pooled with weights n_a·n_b/(n_a+n_b). Intervals come from a stratified
bootstrap (4,000 draws), p values from a permutation test with labels shuffled within each metal (10,000 draws).
Seven calibrated metals have both native and absent sites: Co, Cu, Fe, Mo, Ni, W and Zn. Pt and Ru have no native
sites.

## Q1 Does nature's choice of first shell bring a site closer to ΔG_H ≈ 0?

**Weakly, and not robustly.**

| Native − absent, pooled over metals | Difference | 95 % interval | p |
|---|---|---|---|
| share with \|ΔG_H\| ≤ 0.2 eV | +12 points | +4 to +21 | 0.005 |
| share with \|ΔG_H\| ≤ 0.3 eV | +10 points | +1 to +19 | 0.03 |
| share with \|ΔG_H\| ≤ 0.5 eV | +13 points | +4 to +22 | 0.008 |
| mean \|ΔG_H\| | −0.07 eV | −0.23 to +0.11 | 0.37 |

- **It depends on the definition of "native".**
  - The ≤ 0.3 eV advantage is significant only at the 5-entry threshold.
  - At 1, 2 or 20 entries it shrinks to +6 to +8 points (p = 0.10 to 0.24).
  - The mean distance from the optimum doesn't differ.
- **It disappears under the calibration error (Q2).**
- **It is metal-specific.** Foreign arrangements (an enzyme shell on the wrong metal) are no better than absent ones:
  +1 point at ≤ 0.3 eV (−6 to +8, p = 0.8). If the shell helps at all, it helps only together with the metal that
  nature pairs it with.
- **It goes in both directions by metal.** Share within 0.3 eV, native against absent:

| Metal | Cu | Ni | Zn | Fe | Co | Mo | W |
|---|---|---|---|---|---|---|---|
| native | 0.50 (18) | 0.42 (26) | 0.62 (16) | 0.78 (36) | 0.11 (18) | 0.00 (6) | 0.00 (7) |
| absent | 0.12 (51) | 0.17 (53) | 0.18 (34) | 0.63 (52) | 0.53 (53) | 0.45 (47) | 0.06 (52) |

  (Number of sites in brackets.) The Mo and W calibrations have leave-one-out errors of 1.0 to 1.2 eV, and these
  metals have only 6 and 7 native sites.

## Q2 Does Q1 survive the xTB calibration error?

**No.**

- **How the error was drawn:** one offset error per metal (MAE/√n_pairs) and one error per site (the leave-one-out
  MAE, used as a normal SD), 2,000 draws.
- **Result:** the native − absent difference at ≤ 0.3 eV becomes −0.2 points (−9 to +8). It is positive in 48 % of
  the draws.
- **Reading:** with site errors of 0.3 to 0.5 eV (1.0 to 1.2 eV for Mo and W), xTB can't resolve a ±0.3 eV window
  finely enough to settle Q1. DFT has to (Q5).

## Q3 Stability as the second axis

**Clear and robust: native arrangements hold their metal worse.**

The measure is the xTB escape energy: the energy for the metal to leave its site and sit on intact carbon. It is a
lower bound of the barrier. 3.5 eV corresponds to surviving one hour of pyrolysis at about 800 °C.

| Native − absent, 9 metals | All sites | At most one C donor |
|---|---|---|
| escape energy | −1.3 eV (−1.6 to −1.0) | −0.9 eV (−1.3 to −0.6) |
| holds the metal at 800 °C | −33 points (−41 to −25) | −24 points (−32 to −15) |
| holds the metal at 1000 °C | −26 points (−33 to −19) | −14 points (−21 to −6) |
| near the optimum **and** holds at 800 °C | −9 points (−14 to −3), p = 0.01 | −5 points (−11 to +1), p = 0.14 |

All p values for the stability rows are < 0.002.

**Why (Q3b).** The gap comes from site type and donors, not from any "enzyme effect".
- Enzyme shells map onto graphene as:
  - single vacancies with three donors: 45 % of native sites against 8 % of absent ones;
  - more O donors (1.35 against 0.92 per site);
  - almost no C donors (0.22 against 1.26).
- Within a metal, a single vacancy costs 1.7 eV of escape energy, each S 1.3 eV, and each O 0.9 eV.
- After metal, site type and donors are accounted for, the group terms are −0.03 eV (native) and +0.09 eV (absent).

One way to read it: a protein holds its metal with the folded scaffold, not with the first shell alone, and the first
shell by itself is weakly binding in carbon.

**DFT agrees in direction.**
- On the 64 sites with both values, the xTB escape energy ranks like the DFT formation energy (Spearman −0.69) and
  the dissolution potential (+0.64).
- Of the 55 native DFT sites with E_f, 8 hold their metal (E_f < 0) and 4 also in water (U_diss > 0): the M–N₄ sites
  of Co, Fe, Ni and Zn, whose metal-free reference converged on 29 Oct.
- Of the 11 absent ones, 4 hold their metal and 3 also hold it in water. Most of these DFT sites were chosen for ΔG_H
  (20 come from the random sample), so this is descriptive only.

## Q4 Does the calibration treat both groups alike?

**As far as we can tell, yes, but it rests on enzyme-like sites.**
- The leave-one-out residual of the per-metal offsets has a median of 0.44 eV for native pairs and 0.51 eV for absent
  pairs.
- But 64 of the 84 calibration pairs are native and only 13 are absent. Q5 also tests the calibration on absent
  sites.

## Q5 The DFT run that settles Q1 without selection bias

- **Metals:** the five whose calibration error is ≤ 0.53 eV (Co, Cu, Fe, Ni, Zn).
- **Pool:** sites within 0.8 eV of the optimum that have no DFT yet. Sites further out count as misses for both
  groups; with about 0.5 eV error, they are very unlikely to land within 0.3 eV.
- **Sample:** a seeded random draw of 5 native and 5 absent sites per metal, 50 sites in total. The list is in
  `data/paper/q5_dft_sample.csv`.
- **Hit rate per group:** P(\|ΔG_H\| ≤ 0.8 eV in xTB) × the DFT hit rate in the sample. This replaces the current DFT
  set, which was chosen for being close to zero.
- **Cost:** planned at about 1,750 core-hours (35 core-h per site). The runs took about 91 core-h per site (median,
  every job included), about 5,200 core-hours for the 50 sites.

## Q5 results (all 50 sites, 30 Oct 2026)

`python paper/open_questions.py` → `data/paper/q5_sample_sites.csv`, `q5_calibration_error.csv`, `q5_tests.csv`,
`q5_population.csv`; run-by-run checks in `data/paper/q5_checks.txt` (`python dft/check_sample.py`). All 50 sites
finished within the rule agreed on 29 Oct (a run still unfinished after three 6 h jobs counts as missing): six runs
needed a second or third job, two of them a looser SCF threshold.

**Spin states (Block 4, `data/dft_spin.md`).** Four bare sites (Co–N₂O and Co–O₃ in an SV, Fe–N₂OC and Fe–NOC₂ in a
DV) lie 0.44–0.89 eV lower in a state with a larger moment than the screen found; their ΔG_H rises by as much. All
numbers below include this. With the screen's states the sample gave an error of 0.34 eV, 21 hits within 0.3 eV,
p = 0.04 against batch 3 and +12 points native minus absent.

**Calibration error on sites xTB did not pick.**
- Mean absolute error 0.32 eV against the recorded predictions; 62 % within 0.3 eV; DFT 0.10 eV above the prediction.
  Batch 3 had 0.37 eV.
- Per metal, close to the leave-one-out estimates for Cu, Fe, Ni and Zn (0.48, 0.33, 0.32, 0.35 eV against 0.37,
  0.33, 0.44, 0.53 eV). Co is about twice its estimate (0.13 against 0.07 eV, an offset from few pairs).
- Fe and Zn sites bind H about 0.3 eV more weakly than predicted.
- Native against absent: +0.03 eV (−0.09 to +0.14, p = 0.67), no difference.

**Hit rates.**
- Within 0.3 eV: 22 of 50 (44 %); within 0.2 eV: 19 (38 %). Fe 9 of 10, Cu 1 of 10, Co, Ni and Zn 4 of 10 each.
- A random site from the window does about as well as enzyme knowledge (39 %); xTB's best picks do better (67 %;
  odds ratio 2.5, Fisher p = 0.07), not significant at the 5 % level.

**Native against absent (Q1 at DFT level): same direction as xTB, not resolved.**
- Sample: 12 against 10 of 25 within 0.3 eV, +8 points (−12 to +28, p = 0.75).
- Population (window share × sample hit rate): 83 % of native and 66 % of absent sites lie in the window; an
  estimated 49 % and 35 % reach 0.3 eV in DFT, +8 points (−9 to +25).
- The xTB difference was +10 points; 50 sites cannot resolve a difference of this size.

**DFT does not always keep the modelled site** (16 of 50).
- H moves from the metal to a C donor at three Ni sites (all absent, with C donors).
- A metal–donor distance exceeds 2.6 Å at 13 sites: eight of ten Cu, two Ni, three Zn. Cu–O₃ and Zn–NO₂ (both SV)
  lose their donors even without H. Six of the Cu sites already had the long bond in their xTB H structure; the xTB
  filter checks only the bare site.
- Counting these as misses: +8 points (−12 to +28).

**Stability, where a metal-free reference already existed (20 sites).**
- Fe–N₂C (SV, ΔG_H −0.10 eV, E_f −0.55 eV) and Fe–N₃O (DV, +0.21 eV, −0.86 eV) hold their metal against the bulk
  but sit at the dissolution limit (U_diss −0.17 and −0.02 V).
- Zn–N₄ holds its metal also in water (U_diss +0.35 V) but binds H far too weakly (+0.93 eV).
- No sample site passes both filters.

**Cost:** about 5,200 core-hours, a median of 91 per site (bare + H, every job included).

## Still open; needs compute or desk work

| Question | What it takes | Status |
|---|---|---|
| Q1 at DFT level | Q5 sample | done: 50 of 50 sites (30 Oct); same direction as xTB, not resolved |
| DFT stability for the sample | E_f/U_diss for new arrangements: empty-site reference per arrangement | future work (`paper/future_work.md`) |
| Mo and W calibration | ~6 more xTB/DFT pairs | Block 5, only if Mo/W matter to the main argument |
| Convergence | cutoff, k-points, cell size on 3 sites | done (Block 3, `data/dft_convergence.md`): ΔG_H within 0.001 eV in cutoff and 0.03 eV in k, E_f within 0.02 eV; 9×9 cell +0.04 eV (Co–N₃C) and −0.25 eV (Co–N₂OC), Ni–N₃ bare not converged |
| Spin states | larger and zero starting moments by a rule fixed before the runs | done (Block 4, `data/dft_spin.md`): headline sites unchanged; four sample bare states 0.44–0.89 eV lower |
| Benchmark against the literature | our M–N₄ ΔG_H against published values | done (`paper/benchmark_mn4.md`) |
| MD escape | 3–5 MACE seeds per site instead of one | future work |

Every Curta or Modal step needs an explicit OK.

## What this means for the approach

1. **Activity.** Enzyme first shells transplanted into graphene are, at best, slightly more often near the HER
   optimum, and only with their own metal. The prior doesn't narrow the search for activity in a way xTB can resolve.
   The Q5 DFT run measures it, and it also tests the xTB stage on sites it did not pick.
2. **Stability.** Enzyme shells are clearly worse at holding the metal. Nature uses three-coordinate, O- and S-rich
   shells, not carbon-rich double vacancies. A mining approach therefore needs the stability filter as much as the
   activity filter.
3. **Which sites pass both filters** (\|ΔG_H\| ≤ 0.3 eV and escape energy ≥ 3.5 eV): 67 of the calibrated sites.

   | Group | Sites | What they are |
   |---|---|---|
   | absent | 46 | almost all Co and Fe double vacancies with one or two C donors (41 of 46) |
   | native | 11 | mostly the familiar N-rich Fe and Co sites: Fe–N₄ (heme), Co–N₄, Fe–N₃O, Fe–N₂O₂, Fe–N₃S |
   | foreign | 10 | mostly C-containing sites on Co, Ni and W |

   So the enzyme sites that survive both filters are largely the M–N–C sites that are already known. The new
   candidates that survive are carbon-containing arrangements that are rare or absent in the PDB.

   An honest framing for the paper: **"the PDB as a prior for single-atom sites: it finds the known Fe/Co–N₄
   optimum, but its own shells are too weakly bound for carbon"**. Q5 then decides whether the activity part holds
   at DFT level.
