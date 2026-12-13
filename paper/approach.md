# The approach, stage by stage: what the existing data shows

Draft, 28 Oct 2026. The numbers come from three sources:
- `python paper/approach.py`: tables in `data/paper/approach_*.csv`, printout in `data/paper/approach_report.txt`;
- the extraction check of `bio/validate.py`: `data/validation/validation.md`;
- what the PDB prior adds over a systematic enumeration: `paper/open_questions.md`.

No new calculations.

## A1 The funnel

| Stage | Count |
|---|---|
| PDB entries with a d-block metal site | 53,868 |
| metal sites | 291,977 |
| representative sites (one copy per group of equivalent copies) | 198,687 |
| … of the nine enzyme metals (V, Mn, Fe, Co, Ni, Cu, Zn, Mo, W) | 157,472 |
| … that map onto a single or double vacancy | 140,331 |
| distinct metal + N/S/O/C arrangements (≥ 1 entry / ≥ 5 entries) | 256 / 173 |
| xTB sites (422 from enzyme environments, 733 from the systematic library) | 1,155 |
| DFT sites with ΔG_H (50 of them from the random sample) | 123 |
| DFT sites with E_f and U_diss | 71 |

Of the 157,472 representative sites of the nine metals, 19,776 come from enzymes of the four reactions (EC search).

**Extraction check.** The PDB annotates its own metal–ligand links (`_struct_conn`, metalc) for 78 % of the sites.
Against those:
- **Precision and recall:** our donor sets have a precision of 0.98 and a recall of 0.94.
- **Exact agreement:** 83 % of the inter-residue donor sets match exactly.
- **Distances:** the median distance difference is 0.000 Å.
- **W is the exception:** exact agreement 0.23, recall 0.52.
- **Cutoff sensitivity:** moving the donor cutoffs by ±0.1 Å changes the donor formula of 7–8 % of the sites.

## A2 Coverage of the design space

The space is 96 arrangements of N/S/O/C donors: 20 in a single vacancy and 76 in a double vacancy.

| Metal | Fe | Zn | Ni | Cu | Co | Mn | Mo | V | W | any |
|---|---|---|---|---|---|---|---|---|---|---|
| in the PDB (≥ 1 entry) | 52 | 45 | 38 | 30 | 28 | 28 | 14 | 13 | 8 | 62 |
| with ≥ 5 entries | 37 | 33 | 26 | 18 | 18 | 17 | 10 | 7 | 7 | 43 |

Across all metals, nature uses about two thirds of the arrangements; per metal it uses far fewer. Mining gives a
prior over the space, and the systematic library completes it.

## A3 Mapping fidelity (relaxed graphene site minus enzyme shell, medians)

| Model | Site | Sites | All donors kept | Angle RMS | Metal out of donor plane, enzyme → model | Δd M–N | Δd M–S | Δd M–O |
|---|---|---|---|---|---|---|---|---|
| DFT | DV | 26 | 100 % | 13° | 0.13 → 0.07 Å | −0.18 Å | −0.15 Å | −0.07 Å |
| DFT | SV | 26 | 92 % | 20° | 0.70 → 0.97 Å | −0.18 Å | −0.16 Å | +0.08 Å |
| xTB | DV | 94 | 98 % | 10° | 0.15 → 0.07 Å | −0.22 Å | −0.15 Å | −0.11 Å |
| xTB | SV | 56 | 98 % | 23° | 0.77 → 1.19 Å | −0.25 Å | −0.06 Å | −0.02 Å |

- **Donors survive.** 98 % of the sites keep all their donors.
- **Double vacancies keep the geometry.** The planar shell is kept, but graphene shortens the metal–N bonds by about
  0.2 Å.
- **Single vacancies push the metal out of the plane** and distort the angles twice as much.

## A4 Prospective test of the xTB stage

How the DFT sites were picked, and what DFT found, taking the best computed H position per site:

| Picked by | Sites | Within 0.2 eV | Within 0.3 eV |
|---|---|---|---|
| enzyme knowledge (batches 1–2, before xTB) | 28 | 21 % (10–40) | 39 % (24–58) |
| calibrated xTB (batch 3, predictions recorded before the runs) | 30 | 43 % (27–61) | 67 % (49–81) |
| random from the xTB window (Q5 sample) | 50 | 38 % (26–52) | 44 % (31–58) |
| calibrated xTB, library | 4 | 2 of 4 | 3 of 4 |
| raw xTB, metals without a DFT offset (Cr, Pt, Ru) | 5 | 0 of 5 | 0 of 5 |

Intervals are 95 % Wilson intervals.

- **Batch 3 against enzyme knowledge:** odds ratio about 3. Fisher p = 0.06 within 0.3 eV and p = 0.10 within
  0.2 eV.
- **Batch 3 against the random sample:** odds ratio 2.5, Fisher p = 0.07 within 0.3 eV (p = 0.65 within 0.2 eV). A
  random site from the window does about as well as enzyme knowledge; the ranking inside the window probably helps,
  but the test does not establish it at the 5 % level. With the screen's spin states (before Block 4) it was odds
  ratio 2.8, p = 0.04.
- **H on the metal only:** the same picture (65 % against 39 %).
- **Recorded predictions against DFT, same site and H position:**
  - mean absolute error 0.37 eV, median 0.24 eV;
  - DFT on average 0.14 eV lower than predicted;
  - 63 % within 0.3 eV of the prediction.

## A5 The xTB stage on all 85 xTB/DFT pairs (leave-one-out offsets)

| Window | DFT hits (base rate) | AUC | Picked by xTB | Precision | Recall | Enrichment |
|---|---|---|---|---|---|---|
| 0.2 eV | 21 of 85 (25 %) | 0.79 | 39 | 41 % | 76 % | 1.7× |
| 0.3 eV | 34 of 85 (40 %) | 0.79 | 46 | 59 % | 79 % | 1.5× |

- **Rank correlation:** Spearman 0.56 with leave-one-out offsets, 0.49 raw.
- **Mean absolute error:** 0.62 eV leave-one-out, 0.81 eV raw. The error includes H on S (1.1 eV) and Mo/W (1.0–1.2 eV).

## A6 Compute

| Stage | Core-hours |
|---|---|
| all xTB relaxations: scan, library, stability, supports, reactions | ~400 |
| all finished pw.x outputs on graphene (759) | ~22,600 |
| the random sample (50 sites) | ~5,200 |
| one DFT site (bare + one H position, every job included; median of the random sample) | ~91 |

The whole xTB stage costs about as much as four to five DFT sites. The earlier estimate of 35 core-hours per site
(also the planning figure for the sample) was too low by a factor of 2.5.

## A7 DFT counts of the results text

`data/paper/approach_dft_summary.csv`, sites picked for DFT and the random sample apart:

| | Sites | Within 0.1 / 0.2 eV | Metal in vacancy (of the 0.2 hits) | With E_f | E_f < 0 | and U_diss > 0 |
|---|---|---|---|---|---|---|
| picked | 73 | 13 / 22 | 20 | 51 | 8 | 5 (3 within 0.2 eV: Co–N₄, Co–N₂OC, Co–N₃C) |
| random sample | 50 | 11 / 17 | 16 | 20 | 4 | 2 (neither within 0.2 eV) |

## What this says about the approach

1. **Extraction from the PDB is reliable,** with precision 0.98 and recall 0.94 against the PDB's own annotation.
   W is the exception.
2. **Nature covers about two thirds of the arrangement space overall** (62 of 96), but much less per metal (8 to 52).
   The PDB is a prior, not the whole space.
3. **The mapping onto graphene keeps the donors** (98 % of sites) but changes the geometry. Single vacancies change it
   most.
4. **Calibrated xTB raises the DFT hit rate in a prospective test** from about 40 % (enzyme knowledge 39 %, random
   from the xTB window 44 %) to 67 % within 0.3 eV (p = 0.06 and 0.07). Uncalibrated xTB failed on all five of
   its picks. A few DFT pairs per metal are what make the cheap stage work.
5. **The whole xTB stage costs about as much as four to five DFT sites.**
6. **What the PDB prior adds over a systematic enumeration** (`paper/open_questions.md`):
   - it contains the known Fe/Co–N₄ optimum;
   - it brings no resolvable enrichment in HER activity at xTB level;
   - its shells hold metals more weakly, because they are single-vacancy and O/S-rich.
7. **The random DFT sample (Q5, 50 sites) measures the xTB stage on sites it did not pick:** error 0.32 eV against
   the recorded predictions, in line with the leave-one-out estimates except for Co; native and absent sites differ
   by +8 points within 0.3 eV (−9 to +25), the direction of xTB but not resolved (`paper/open_questions.md`, Q5).
   Four bare sites of the sample had a lower spin state than the screen found (Block 4, `data/dft_spin.md`); the
   numbers include it.
