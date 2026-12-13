# Literature map: SAC synthesis on carbon supports (2026-12-02)

Scope: how M–N–C / N-doped graphene single-atom catalysts are made, with pyrolysis as the main route, and what the
literature says about thermal stability, clustering and metal loss during the heat treatment. Co first, then Fe and
Ni; other metals where they carry mechanism evidence. Purpose: check the SACred assumption that a Co site has to
survive about 1 h at 800–1000 °C (escape thresholds 3.5 eV at 800 °C and 4.2 eV at 1000 °C, prefactor 10¹³ s⁻¹).

AI-assisted draft (Claude, literature search and summary). Under the rules of good scientific practice, mark AI
assistance if any of this text goes into the paper, and re-check every claim against the paper before citing it.

**Check levels:** **full text** = the passage, table or methods section was read in the paper. **abstract** = only the
abstract or the PubMed record was read; the claim stays open. **secondary** = taken from a review, not from the paper
itself. **biblio** = only the bibliographic data was checked. All DOIs below resolved to the listed title and year
(PubMed or publisher record).
Spot check by the main session (2026-12-02): the [6] numbers (6.2 → 1.6 wt% Co, molten NPs at 850 °C, carbide
sublimation and isolated Co at 1000 °C, no N in EELS above 850 °C, 1 h N₂) match the full text; DOIs [5], [6], [7],
[23], [28] resolve to the listed papers. The escape energies in section 5 were recomputed (4.35 and 4.53 eV).

## 1. Pyrolysis recipes

Families: ZIF-8/MOF [1, 5, 6, 11, 12]; polymer or small molecule + metal salt [3, 4, 14, 16]; silica template [3];
oxide template [4]; graphene oxide [2, 63]; NC support + metal source [7, 8, 9]; glucose + dicyandiamide [62]. Gap:
no NaCl-templated Co single-atom recipe was found in open access (see section 6). A dicyandiamide route was found
on 2026-12-08 [62].

| Ref | Metal | Precursor | T (°C) | Time | Atmosphere | Post-treatment | Loading | Site assignment | Aggregates seen? | Check |
|---|---|---|---|---|---|---|---|---|---|---|
| Proietti 2011 [1] | Fe | Fe(II) acetate + phen + ZIF-8, ball-milled (1 wt% Fe in precursor) | 1st: 700 / 850 / 1050; 2nd: 950 | 1 h; 2nd 15 min (best) | 1st Ar; 2nd NH₃ | none besides the NH₃ step | Fe content rises with mass loss | activity study, no atomic assignment | not addressed in main text | full text (main text) |
| Fei 2015 [2] | Co | graphene oxide + CoCl₂ | 750 (doping needs > 550) | 1 h, 20 °C/min ramp | Ar/NH₃ 150/50 sccm | none | 0.57 at% | HAADF-STEM single atoms, WT-EXAFS Co–N, XPS | Co-containing particles at higher Co feed (0.03–1.23 at% series) | full text |
| Liang 2015 [3] | Co | o-phenylenediamine + Co(NO₃)₂ on silica colloid; also CoTMPP, vitamin B12 | 600–1000; best 900 (oPD), 800 (CoTMPP), 700 (B12) | 2 h | N₂ | NaOH (silica), 0.5 M H₂SO₄ 90 °C 4 h, then 2nd heat treatment 2 h, N₂, same T | 7.5 wt% before leaching, 0.14 wt% after | Co–Nx centres, indirect: no Co NPs in XRD, TEM or magnetic data after leaching; EFTEM Co/N maps; SCN⁻ poisoning shifts HER by 435 mV, > 60 % of Co sites blocked (Fig. 4b). No EXAFS, no HAADF | yes: Co NPs before leaching | full text |
| Liu W. 2016 [4] | Co | Co(phen)₂(OAc)₂ on Mg(OH)₂ | 700 (series 500–900) | 2 h | N₂ | HNO₃ removes MgO | 3.6 wt% | EXAFS: Co–N CN 3.7 (1.88 Å) + Co–O CN 1.7 | metallic Co at 900; Co²⁺ at 500–700 | full text |
| Zitolo 2017 [5] | Co | ZIF-8 + phen + Co(II) acetate (0.5 wt% Co), ball-milled | 1050 (flash) | 1 h | Ar | none mentioned | 1.5 wt% (65–70 % mass loss) | EXAFS: no Co–Co; CoNxCy | none: no Co–Co, no metallic reflections | full text |
| Zhang L. 2022 [6] | Co | Co/Zn-ZIF (6.2 wt% Co) | 500–900; 800 standard | 1 h, 2 °C/min | N₂ | – | 1.6 wt% at 800 °C, so Co was lost | HAADF-STEM; in situ ETEM/EELS | clusters at 500, molten NPs at 850 (in situ) | full text |
| Han Z. 2023 [7] | Fe, Co, Ni, Cu | metal salt + N-doped carbon; Cu in two steps | in situ 25–1200; Cu 900 | Cu: 1 h gives NPs; with extra NC, 4 h gives SAs | Ar | – | – | in situ ETEM, XRD | NPs at 500–600, gone at 700–800; Cu NPs back at 1200 | full text |
| Yin S. 2024 [8] | Fe | FeCl₂ on N-doped carbon | series to 1000; site density peaks at 900 | 1 h, 5 °C/min | Ar | – | 1.5 wt% | FeN₄ site density 2.66 × 10¹⁹ g⁻¹ at 900 °C | Fe oxide NPs from 500; only 44 % of FeOx converts | full text |
| Yang Z. 2019 [9] | Cu (also Mo, Sn) | Cu₂O powder upstream of ZIF-8-derived NC (NC made at 950, N₂, 1 h) | 1000 (Mo, Sn: 1000, 1 h) | 5 h, 5 °C/min | N₂, 10 mL/min | – | – | single Cu sites | – | full text (abstract's 1500 K describes Cu₂O vapour near its melting point; the process runs at 1273 K = 1000 °C, main text p. 2 and Methods; checked 2026-12-08) |
| Wang X. 2018 [10] | Co | Co–N–C, CN tuned by T | 800 / 900 / 1000 → Co-N4 / N3 / N2 | – | – | – | – | EXAFS CN | – | abstract; T values secondary [R8]. Publisher page (graphical-abstract text) mentions a 1000 °C step and a second NH₃ step, so CN may not be set by T alone; SI closed (checked 2026-12-08) |
| He Y. 2021 [11] | Co | Co(NO₃)₂ adsorbed on ZIF-8-derived N–C (host carbonised at 1100 °C, 1 h, Ar) | series 300–1100; CoN₄ from ~700; best ORR 900; 1100 worse | in SI (not read) | in situ XAS under vacuum | – | – | in situ XANES/EXAFS: Co–N 1.90 Å at 800 °C, like Co phthalocyanine | 29 % metallic Co at 700 °C (XANES fit), none detected at ≥ 800 | full text (submitted version, OSTI; SI not read; checked 2026-12-08) |
| Zhang X. 2022 [62] | Co | glucose + dicyandiamide + Co(NO₃)₂ | 900 | 2 h | Ar | – | Co feed series | single Co only at the lowest Co feed | yes: 30–70 nm carbon-encapsulated fcc Co NPs at higher feed | full text (checked 2026-12-08) |
| Hu W. 2021 [63] | Co | graphene oxide + CoCl₂ | 900 | 1 h | Ar/NH₃ 100/50 sccm | – | 0.40 at% (single sites) | EXAFS CoN₄ (CN ~4, 1.95 Å) | yes: ~20 nm Co NPs at 1.32 at% | full text (checked 2026-12-08) |
| Wang Q. 2020 [12] | Zn | ZIF-8 | 500–900; ZnN₄ by 600; best 800 | – | – | – | – | porphyrin-like ZnN₄ | – | abstract |
| Wang Y. 2019 [13] | Co | one-pot Co²⁺–SCN⁻ precursor | not in abstract | – | – | – | – | – | Co escapes from incompletely sealed particles | abstract |
| Han A. 2018 [14] | Co, Ni, Cu, Mn, Pd | polymer encapsulation | 200–900 series | – | – | – | – | – | – | abstract |
| Chen Y. 2023 [15] | Ni | T series | T sets loading, CN, bond length, valence | – | – | – | – | – | – | abstract |
| Lefèvre 2009; Wu 2011 [16, 17] | Fe; Fe/Co (PANI) | classic Fe/N/C, PANI-derived | not checked | – | – | – | – | – | – | biblio |

## 2. Mechanism and thermal stability

**Formation window (when single atoms appear)**
- Fe salt on NC: Fe₂O₃ (≥ 350 °C) → Fe₃O₄ (~500) → FeO (800) → Fe, by carbothermal reduction. NPs from 500 °C,
  Ostwald growth at 800, large NPs break up at 1000. FeN₄ from 600, site density highest at 900. NPs below about
  7 nm release atoms, NPs above about 10 nm coalesce [8] (full text).
- In situ ETEM/XRD for Fe, Co, Ni, Cu: ions → NPs at 500–600 °C, NPs → single atoms at 700–800 °C. DFT barriers
  0.29 eV (ion → NP) and 0.56 eV (NP → SA); Cu₃ → CuN₄ exothermic by 3.29 eV [7] (full text).
- Co: Co–O/Co–OH → CoN₄ from ~700 °C (29 % metallic Co left at 700, none detected at ≥ 800), best at 900. CoN₄
  is kept up to 1100 °C in vacuum, on a host pre-carbonised at 1100 °C [11] (full text). Co–N–C doping needs
  > 550 °C [2] (full text).
- Fe: Fe(II)–O₄ species below 600 °C; above 600 single Fe atoms move through the gas phase to N–C defects and form
  Fe–N₄. Non-contact pyrolysis at 1000 °C (Fe precursor in a separate boat) also gives Fe–N₄ [18] (full text,
  submitted version).
- Zn in ZIF-8: ZnN₄ already by 600 °C [12] (abstract). Zn(CN)₂ decomposes above about 800 °C; Zn boils at 907 °C, so
  most Zn leaves during ≥ 900 °C steps; NH₃ etches carbon and removes more Zn [1] (full text).

**Upper limit: clustering, carbides, metal loss**
- Co/Zn-ZIF in situ [6] (full text): Zn gone by 500 °C; Co clusters at 500; dispersion at 700–800; molten Co NPs at
  850 that etch the support and dissolve carbon (Co₂C/Co₃C); carbide NPs sublimate at 1000 (vacuum). Isolated Co
  atoms stay at 1000 °C in in situ HAADF (vacuum; held 520 s, checked 2026-12-02). Furnace run at 800 °C: Co falls from
  6.2 to 1.6 wt%. On MgO, Al₂O₃ or SiO₂ the same Co forms particles. N is no longer seen in EELS above 850 °C.
- Co(phen) on MgO template: metallic Co at 900 °C, Co²⁺ at 500–700 [4] (full text).
- Cu: NPs re-form at 1200 °C, linked to N loss; on N-free carbon Cu NPs only grow [7] (full text).
- Co–N CN falls from 4 to 2 between 800 and 1000 °C [10] (abstract; T values secondary).
- Fe: judged not to leave the solid up to 1050 °C, so Fe content rises with mass loss [1] (full text).
- Loading: activity levels off at 2–3 wt% Co [5]; the best Fe/N/C has < 3 wt% Fe and M/N/C is typically pyrolysed at
  900–1100 °C [8]; extra Co feed gives particles [2] (all full text). Low-T routes reach 3.7–8.3 wt% (section 3).
- T controls Ni loading, CN, bond length and valence [15] (abstract).

**Atom emission and trapping (sites exchange with particles)**
- Pd NPs inside an N-doped carbon shell: no change below 800 °C; above 800 they shrink and vanish, a 5.5 nm NP within
  90 s at 900 °C, by atom emission and trapping at N defects [19] (full text).
- Pd, Pt, Au NPs → thermally stable single atoms above 900 °C in inert gas; sintering and atomization compete; Pd-N₄
  is the more stable state [20] (abstract).
- Ni NPs drill into N-doped carbon and leave Ni atoms behind [21] (abstract).
- Cu₂O vapour is trapped by N-rich carbon at 1000 °C, 5 h [9] (full text).
- Atom trapping on oxides (Pt/CeO₂, 800 °C in air) as the general concept [22] (abstract).
- HCN vapour breaks up FeOx more effectively than NH₃; Fe-N₄ onset at 800 °C [23] (abstract).

**Energetics (DFT)**
- TM atoms in single and double vacancies of graphene, with migration barriers [24] (abstract; values not read).
- Metal atoms trapped in single vacancies have higher diffusion barriers [25] (abstract).
- N raises the Fe migration barrier and site stability [26] (abstract).
- Clustering in C3 and N4 defects [27] (abstract).
- 60 first-row SACs: double vacancy binds more strongly than single vacancy; C coordination binds more strongly than
  N; for late TMs N weakens binding [28] (abstract). Relevant to Co-N3C vs Co-N2OC.
- Pt on defective carbon: Pt–C(dangling bond) binding −8.51 eV vs Pt cohesive energy −5.37 eV; NPs survive annealing
  at 1173 K [29] (full text; this is a NP-anchoring study).
- Co(Cp)₂ dissociation 4.91 eV on bare NC vs 3.54 eV next to Pt₁ [30] (full text).
- No experimental Co detachment or migration energy from an M–N–C site was found.

**Typical window.** Single atoms appear from 600–700 °C. Recipes hold 1–2 h at 700–1050 °C, sometimes followed by a
second step. Co clustering or carbide formation shows up at 850–900 °C when the N-rich trap is weak or the Co load is
high [4, 6]. With an N-rich ZIF matrix, single Co survives 1050 °C for 1 h [5].

## 3. Other approaches

| Method | Idea | Typical T | Pros / cons | Key refs | Check |
|---|---|---|---|---|---|
| ALD | self-limiting precursor pulses on defects or pre-placed atoms | 150–300 °C (on a support made at 900) | precise, low T / slow, costly; Co(Cp)₂ gives NPs on bare NC (0.5 wt%), SAs next to Pt₁ (1.8 wt% Co) | Yan 2015 [31]; Li J. 2021 [30] | abstract; full text |
| CVD / vapour trans-metalation | FeCl₃ vapour replaces Zn in Zn–N₄ | 750 °C | high site density (1.92 × 10²⁰ g⁻¹) / needs Zn–N–C template | Jiao 2021 [32] | abstract |
| Gas transport / thermal emitting | bulk oxide or NP releases atoms, N-rich carbon traps them | 900–1000 °C | uses bulk precursors / long holds (up to 5 h) | Yang Z. 2019 [9]; Li Jingkun 2020 [18]; Zhou H. 2020 [19] | full text; full text (submitted version); full text |
| Low-T pyrolysis | H₂ or molten-salt trans-metalation lowers the T | 360–450 °C | 3.7–8.3 wt% loading, no NPs / precursor-specific | Yin S. 2024 Angew [33]; Cheng 2025 [34]; Kaushik 2024 [35] | abstract |
| Electrochemical deposition | cathodic or anodic CV in dilute metal salt | RT | > 30 SACs, simple / single atoms only up to about 3.5–4.7 wt% Ir | Zhang Z. 2020 [36] | full text |
| Photochemical | UV reduction of adsorbed precursor | RT | / loadings usually < 0.5 % to avoid sintering (up to 1.5 wt% shown) | Liu P. 2016 [37] | abstract |
| Shockwave / Joule heating | ms pulses at 1500–2000 K, long off times | 1500–2000 K, ms | fast, kinetic trapping / small batches | Yao 2019 [38]; Huang 2020 [29] | abstract; full text |
| Laser solid phase | ns IR laser on precursor-loaded graphene oxide film | ~1350 K measured (model peak 1693 K) | seconds, graphene support / Pt aggregates at 10 mM precursor | Peng 2021 [39] | full text |
| Flash heating | short high-T pulse sets Co-N4 vs Co-N5 | T-dependent | coordination control | Luo 2025 [40] | abstract |
| Ball milling / abrasion | mechanochemistry creates defects and disperses metal | RT | kg scale / mostly oxides | Han G.-F. 2022 [41]; Zhang H. 2022 [42] | abstract |
| Spray atomization | ultrasonic spray of dilute precursor, then calcination | 400 °C, air, 2 h | 19 SACs incl. Co₁/N–C, > 1 kg/day / mainly oxide supports | He X. 2022 [43] | full text |
| Dry-solid electrochemical | solid-state electrochemistry | – | very high loading (Pt 35 wt%, Fe 17.6 wt%) | Gong 2025 [44] | abstract |

## 3b. Non-carbon support: MoS2 (2026-12-03)

Question: has a SAC-like site been placed on MoS2? Yes, many times, but the first shell is always S from the host
(metal in an S vacancy or in place of Mo). No N/O-donor (enzyme-like) site grafted onto MoS2 was found (one web
search, not a systematic review). Synthesis temperatures were not recorded here. DOIs checked against Crossref.

| Ref | Metal | Site | Reaction | Finding | Check |
|---|---|---|---|---|---|
| Hinnemann 2005 [45] | – (Mo edge) | MoS2 edge, chosen by analogy to the nitrogenase active site | HER | activity criterion derived from metals and enzymes points to MoS2; MoS2 NPs on graphite at 0.1–0.2 V overpotential | abstract |
| Deng 2015 [46] | Pt (also Co, Ni) | metal atom replaces Mo in the basal plane | HER | single-atom doping activates the in-plane S of the inert basal plane | full text |
| Liu G. 2017 [47] | Co | isolated Co bound covalently to basal-plane S vacancies, monolayer | HDO | rate per Mo 34× undoped monolayer at 300 °C; active at 180 °C without S loss | full text |
| Luo 2018 [48] | Pd | spontaneous Pd doping creates S vacancies | HER | S vacancies change H adsorption and add active sites | abstract |
| Qi 2019 [49] | Co | array of single Co atoms bound covalently to distorted 1T-MoS2 | HER | – | abstract |
| Pattengale 2020 [50] | Ni(II) | single Ni on 1T-MoS2 | HER | title: active site evolves dynamically and reversibly; method and conditions not read | biblio |
| Wu W. 2023 [51] | Pt | Pt on submonolayer MoS2−x | HER | – | biblio |

**Synthesis of [46–48] (checked 2026-12-03).**
- **Deng 2015 [46]:** full text read (`literature/c5ee00751h.pdf`, ESI not read). One pot: 900 mg
  (NH₄)₆Mo₇O₂₄·4H₂O + 0.442 mL 0.19 M H₂PtCl₆ in 20 mL water, plus 10 mL CS₂, 40 mL steel autoclave under Ar,
  400 °C, 4 h; then saturated NaOH(aq), 60 °C, 3 h; washed (water, ethanol), dried 100 °C. Co–MoS2 and Ni–MoS2 the
  same way with 0.085 g Co(NO₃)₂·6H₂O or 0.084 g Ni(NO₃)₂·6H₂O. Reference Pt/MoS2: impregnation of 200 mg MoS2,
  H₂ at 250 °C, 1 h. Loadings (ICP-OES): Pt 1.7, Co 1.7, Ni 1.7 wt% (Pt/MoS2 1.6). Product: few-layer nanosheets
  (layer distance 0.62 nm). Site: Pt replaces Mo (HAADF-STEM single atoms in the plane; EXAFS Pt–S peak ~2.2 Å, no
  Pt–Pt). The metal enters during MoS2 growth, not after.
- **Liu G. 2017 [47]:** full text read (accepted manuscript, `literature/mos2-monolayer-…-6t8vljdq0e.pdf`) and SI.
  Monolayers (SMoS2): 0.5 g bulk MoS2 in 4 mL 1.6 M n-BuLi/hexane, 48 h, N₂; washed with 50 mL hexane, dried under
  N₂; 250 mL water, sonicated (Li + H₂O → H₂ separates the layers); centrifuged 5000 rpm, 15 min, supernatant kept;
  HCl to pH ~7, washed, vacuum-dried 12 h (AFM, 100 flakes: 56 % monolayer, 28 % bilayer, 13 % trilayer). Li
  treatment raises basal S vacancies (EPR ≥ 5.4×, 7.57 × 10¹⁷ g⁻¹). Co: 50.6 mg Co(OAc)₂·4H₂O + 36 mg thiourea in
  1 mL water overnight → Co(thiourea)₄²⁺; added to 50 mL of 1 mg mL⁻¹ SMoS2 colloid (30 v/v% isopropanol/water,
  50 mg PVP); autoclave 160 °C, 24 h (low Co concentration to avoid nucleation); washed 3×, vacuum-dried 12 h;
  H₂ at 300 °C, 1 h. The thiourea ligand decomposes (no IR bands, SI). H₂ step creates S vacancies next to Co.
  Co 1.8 wt%, no loss after catalysis. EXAFS: Co–S CN 4.1(2) at 2.21(1) Å, Co–Mo CN 1.1(3) at 2.59(3) Å. DFT (SI):
  Co atop Mo is the best adsorption site (−2.906 eV); after S loss next to it Co fills the S vacancy (−4.063 eV).
  Co sits at edges and on the basal plane and migrates during catalysis. SI notes Li exfoliation may not be
  practical at large scale. Preview by Shi 2017 [56] (secondary): basal S vacancies of Li-exfoliated MoS2 come from
  charge transfer and S leaching; per-Co rate 89× a CoMoSx/Al₂O₃ reference.
- **Luo 2018 [48]:** full text (Methods) read; numbers re-checked in the source. MoS2: 0.5213 g (NH₄)₆Mo₇O₂₄·4H₂O +
  1.035 g thiourea in 30 mL water, sonicated 1 h, 50 mL Teflon autoclave, 180 °C, 24 h; washed 4× (centrifugation),
  dried 50 °C, 12 h. Doping: 40 mg MoS2 in 30 mL H₂O, sonicated 1 h, Pd(OAc)₂ solution added (amount not given;
  same route for H₂PtCl₆ and H₂AuCl₄), 60 °C, 12 h; filtration, dialysis. No annealing. Product: powder of
  few-layer flower-like nanosheets (SI). ICP-OES: Pd0.02MoS1.82 (pristine MoS1.87); "1 wt%" in the abstract vs
  atomic ratio in the SI (units to reconcile). Pd replaces Mo (EXAFS: Pd–S, no Pd–Mo shell; R-space peak 1.84 Å,
  uncorrected); S vacancies form by spontaneous redox (E° = 1.031 V); partial 2H → 1T. HER (0.5 M H₂SO₄):
  η10 89 mV (glassy carbon), 78 mV on carbon paper; MoS2 328 mV; 5000 cycles, > 100 h on carbon paper.

## 3c. Tuning a 2D support from the other side (2026-12-03)

Question: can the activity of a site on top be tuned by non-covalent functionalisation of the bottom side? No paper
with a single-atom site on top and a molecular layer underneath was found (four web searches). Closest evidence:

| Ref | System | Finding (from title/abstract snippet) | Check |
|---|---|---|---|
| Li G. 2020 [52] | monolayer MoS2 films on different substrates | substrate interaction raises HER activity of the MoS2 film | biblio |
| Wang C. 2022 [53] | monolayer MoS2 + supramolecular H-bonded 2D superlattices | molecular layers dope MoS2 and raise catalytic activity; charge transfer depends on the substrate | biblio |
| Li W. 2023 [54] | single atoms on graphene over an electride (DFT) | interlayer charge transfer from below regulates single-atom activity | biblio |
| Montes-García 2022 [55] | review: Janus 2D materials by asymmetric molecular functionalisation | one-sided layers dope the sheet and change the reactivity of the other side | biblio |

Synthesis implication (derived here): two of the three MoS2 SAC routes add the metal after the MoS2 is made and
are mild (Luo [48]: aqueous, 60 °C, 12 h; Liu [47]: hydrothermal 160 °C, 24 h, then H₂ at 300 °C, 1 h). A
non-covalent bottom layer could survive the Luo conditions; 160–300 °C depends on the molecule. Deng [46] builds
the metal in during MoS2 growth (CS₂, 400 °C), so it cannot be combined with a pre-made bottom layer
unless a doped film is grown first and then transferred (as in Fu [60], below). Graphene
M–N–C pyrolysis (800–1000 °C) is far harsher. All three products are powders or colloids with both sides exposed;
a defined bottom side needs a monolayer on a substrate (CVD or exfoliated MoS2 placed on the molecular layer, then
single atoms added from solution on top).

**Routes without an autoclave (checked 2026-12-03).** In [47] and [48] the autoclave is needed only for the
MoS2 (or, in [47], the Co step); the metal step itself can be done without one:
- Luo [48]: Pd(OAc)₂ on pre-made MoS2 in a round-bottom flask, 60 °C, 12 h (full text). **Correction
  (2026-12-03, SI Note 2):** stoichiometric 2H-MoS2 (Mo:S = 1:2, only Mo(IV)) takes up no Pd under the same
  conditions (Pd in the solid below the ICP detection limit; solution 12.12 → 11.87 µg mL⁻¹). The reductant is
  Mo(III) in the defective solvothermal MoS1.87 (Mo(IV)/Mo(III) −0.04 V); Pd(II) is reduced, fills the Mo vacancy
  and ends as Pd(II)–S (EXAFS CN 4.3, Pd–S 2.33 Å). Commercial or CVD MoS2 therefore does not work as is. On the
  same MoS1.87, Pt(IV) and Au(III) were reduced to metallic Pt(0) and Au(0), not single atoms (SI Note 2). The
  authors chose Pd for the low Ksp of PdS (2.03×10⁻⁵⁸ vs FeS 6.3×10⁻¹⁸, CoS 10⁻²²–10⁻²⁶, NiS 10⁻¹⁹–10⁻²⁶; SI
  Table 2). Pd sites themselves are inactive in their DFT; the S next to Pd has ΔG_H = −0.02 eV.
- Shi Y. 2020 [57], full text (SI not read): room-temperature electrodeposition. ce-MoS2 (Li intercalation,
  details in SI) drop-cast (5 µL) on a 3 mm glassy-carbon electrode. Cu underpotential deposition at +0.10 V vs
  Ag/AgCl in Ar-saturated 0.1 M H₂SO₄ + 2 mM CuSO₄; at this potential only UPD occurs, so growth stops at single
  atoms. Then galvanic replacement at open circuit, >20 min, in Ar-saturated 0.05 M H₂SO₄ + 5 mM K₂PtCl₄. Pt on the
  Mo top site, 5.1 wt% (ICP-OES, unchanged after HER), η10 ≈ 59 mV, 17.14 A mg⁻¹ at η = 0.05 V (114× Pt/C). Same
  route for Pd, Rh, Sn, Bi, Pb and for ce-WS2 / ce-MoSe2. The only autoclave in the paper is the aqua-regia
  digestion for ICP (230 °C, 12 h), i.e. analysis.
- Liu H. 2020 [58], full text (SI not read): CVD monolayer MoS2 (1H) on SiO₂/Si dipped into ethanolic HAuCl₄
  (10⁻²–10⁻⁹ M) for 10 min, rinsed in isopropanol, N₂-dried, 10 min vacuum. Temperature not stated (no heating
  mentioned). Au sits on top of S (S–Au–Cl complex); DFT: this site is 550 meV more stable than the alternatives.
  No vacancies needed ("defect-free"; no defect density measured). ~8 complexes per 100 nm² at 10⁻⁶ M (from the
  threshold-voltage shift, matches HR-STEM). Effect: p-type doping. Ag via AgNO₃ also shown; Pt, Ni, Fe only
  proposed. No catalysis tested. Mechanism (full text): MoS2 (−0.090 V) reduces Au(III) (AuCl₄⁻/AuCl₂⁻ 0.926 V)
  to Au(I) (XPS Au 4f7/2 84.5 eV); soft Au(I) binds the soft S lone pair (S 2p +0.8 eV). Cl ligands are needed:
  Au–S binding −1.4 eV with 3 Cl, −0.86 eV without (DFT, SIESTA/PBE); Au:Cl = 1:3 by XPS. The water-free solvent
  prevents Au(I) disproportionation to Au(0) clusters. FET doping unchanged after 1 year. The authors expect soft
  Pt and Ni to bind more strongly than Fe and Ti (HSAB argument, not tested).

For a bottom-functionalised monolayer (derived here, not tested): [58] already works on a substrate-supported
monolayer with one side exposed, at room temperature, so it is the most direct template; the Cl ligand stays on
Au. [57] needs an electrode under the MoS2, so the molecular layer would sit between electrode and MoS2 and must
pass current. [48] would need a defective, Mo(III)-rich film; a stoichiometric CVD monolayer is not expected to
reduce Pd(II) (SI Note 2). Unverified further
lead (search snippet only): Cu single atoms intercalated into 1T-MoS2 by stirring with Cu metal at room
temperature.

**Fe, Co and Ni on MoS2 (checked 2026-12-03, full texts, SIs not read).** The three spontaneous routes above
rely on MoS2 reducing the metal ion (Luo [48], Liu H. [58]) or on the metal replacing Cu (Shi Y. [57]), and on a
soft metal binding S. Fe²⁺/Fe (−0.45 V), Co²⁺/Co (−0.28 V) and Ni²⁺/Ni (−0.26 V) lie below Mo(IV)/Mo(III)
(−0.04 V, [48]) and Cu²⁺/Cu (+0.34 V), so none of the three is expected to give Fe, Co or Ni (derived here from
textbook standard potentials, not tested). Shi Y. [57] made Pt, Pd, Rh by exchange and Cu, Pb, Bi, Sn by direct
UPD, no 3d metal except Cu. Routes that do give Fe, Co or Ni:
- Qi 2019 [49], assembly/leaching: pre-made Co or Ni nanodisks, or Fe₂O₃ nanodisks, sonicated with MoS2
  nanosheets (24 h, 4 °C), drop-cast on carbon paper, then CV in 0.5 M H₂SO₄ between 0.1 and −0.4 V, 50 cycles;
  the particles dissolve and leave single atoms bound by M–S bonds on top of Mo, and 2H turns into distorted 1T.
  Co 3.54 wt% (ICP-MS), onset η 42 mV (0.5 M H₂SO₄). SA Fe and SA Ni were made the same way; both are better than
  MoS2 but worse than Co (data only in SI). Co added as ions, clusters or particles gave lower activity (SI
  controls). Not autoclave-free overall: the MoS2 is solvothermal (220 °C, 18 h) and the Fe₂O₃ nanodisks are
  hydrothermal, but the single-atom step itself runs at ≤ room temperature.
- Fu 2020 [60], in-growth Fe doping: Fe₃O₄ particles on the facing substrate during LPCVD (850 °C, 15 min,
  Ar/H₂/S), Fe replaces Mo (STEM intensity ratio 0.38), 0.3–0.5 at% (XPS, little tunability). Monolayers
  transferred with PMMA/30 % KOH onto hBN/SiO₂ or TEM grids. No catalysis tested (magnetism paper).
- Zhang Z. 2020 [59], electrochemical deposition: Methods list 15 metals incl. Fe (FeCl₃), Co (CoCl₂), Ni (NiCl₂);
  100 µM precursor in 1 M KOH, cathodic 0.10 to −0.40 V (10 cycles) or anodic 1.10–1.80 V (3 cycles), 5 mV s⁻¹,
  room temperature. On MoS2 only Ir is shown; Fe/Co/Ni results are not in the main text. Anodic deposition
  partly oxidises MoS2.
- Pattengale 2020 [50]: Ni replaces Mo in 1T-MoS2, made from a Ni–Mo polyoxometalate with thioacetamide in an
  autoclave (180 °C, 24 h); not mild. Operando XAS: reversible Ni(0) in alkaline, unchanged Ni site in acid.
- Du 2025 [61]: Ni photodeposition on commercial MoS2 at room temperature (300 W Xe, 530 nm filter, 1 h, pH 2.0);
  HRTEM shows NiS particles, so not a single-atom route.

For a bottom-functionalised monolayer and Fe (derived here, not tested): (i) grow Fe-doped MoS2 by CVD [60] and
transfer it onto the molecular layer, so the hot step never meets the molecule; Fe then sits in the lattice
(Mo site, six S), not on top. (ii) Leach Fe-oxide nanodisks on an electrode-supported monolayer [49]; this needs an
electrode under the MoS2, as in [57]. (iii) Cathodic deposition from FeCl₃ in KOH [59] on MoS2 is untested. Fe is
S-coordinated in all cases, closer to Fe–S enzyme sites than to the N/O first shells used in SACred (idea).

## 4. Reviews

- Ji S. et al., Chem. Rev. 2020 [R1]: chemical synthesis of SACs. biblio.
- Kaiser S. K. et al., Chem. Rev. 2020 [R2]: SAC design for catalysis, incl. synthesis and stability. biblio.
- Liu X. et al., Chem. Commun. 2025 [R3]: thermodynamics and kinetics of metal-atom migration during synthesis. abstract.
- Zhang J. et al., Chem. Rev. 2026 [R4]: high-loading SACs. abstract.
- Guo J. et al., RSC Adv. 2022 [R5]: minireview, dry vs wet routes. full text (section structure).
- Further: Wang J. 2018 (high loading) [R6], Zhou B. 2025 (ultrafast synthesis) [R7], arXiv:2104.04370 [R8]
  (used only as the secondary source for [10]).

## 5. Relevance to SACred

- **800–1000 °C / 1 h matches practice, but as the short end.** Co recipes: 750 °C 1 h [2], 800 °C 1 h [6], 900 °C 1 h [63], 900 °C 2 h [62],
  900 °C 2 h + 2 h [3], 1050 °C 1 h [5]. Fe recipes reach 1050 °C [1]. Holds of 2–5 h and second heat treatments are
  common [3, 4, 7, 9]. A conservative upper case is 1050 °C for 5 h. With the project's formula
  (E = kT ln(ν t), ν = 10¹³ s⁻¹) that gives 4.35 eV for 1 h and 4.53 eV for 5 h at 1050 °C (derived here, not from a
  paper). Both stay below the S3 gate (4.7 eV) and the xTB escape energies (5.73 and 6.64 eV).
- **The competing state is a Co particle or carbide, not Co on intact graphene.** Co forms metal or molten carbide NPs
  at 850–900 °C when trapping is weak [4, 6], and Co is lost from the solid (6.2 → 1.6 wt% [6]). In N-rich ZIF
  carbon single Co survives 1050 °C for 1 h [5] and in situ 1000 °C for 520 s in vacuum [6]. This supports μ_Co from bulk Co and Co carbides
  (stability_plan item d) over a kinetic escape barrier alone.
- **Sites are in exchange, not frozen.** Atoms leave particles and are retrapped at 700–1000 °C [7, 8, 18, 19, 20].
  The relevant quantity is the free energy of the site against the particle (ab initio thermodynamics, as the
  Heenen feedback asks); the escape rate only sets how fast equilibrium is reached.
- **N loss is real at the top of the window.** Co–N CN drops from 4 to 2 between 800 and 1000 °C [10, secondary T],
  N disappears from EELS above 850 °C in vacuum [6], and Cu re-clusters at 1200 °C with N loss [7]. This supports
  step S2 and suggests that N3 or N2 sites, not N4, are the high-T end states.
- **Atmospheres:** Ar or N₂ for the main step; NH₃ as a short second step (950 °C, 15 min [1]) or mixed in (Ar/NH₃
  3:1, 750 °C, 1 h [2]). NH₃ etches carbon and adds N, so the S2 upper bound (NH₃/H₂) applies only to short windows.
  HCN [23] and H₂ [33] are newer options. In situ TEM evidence [6, 7, 19] is in vacuum or low pressure, so its
  N chemical potential is far below furnace conditions.
- **N₂ pressure and μ_N (check 2026-12-02, `dft/mu_n_pressure.py` → `data/mu_n_pressure.csv`, ideal gas, harmonic
  N₂):** μ_N = ½ μ_N₂ at 1000 °C and 1 bar is −1.355 eV/N against ½(E + ZPE). Lowering p(N₂) shifts it by
  ½ kT ln p: −0.25 / −0.51 / −0.76 eV/N at 10⁻² / 10⁻⁴ / 10⁻⁶ bar (800 °C: −0.21 / −0.43 / −0.64). This applies to
  Ar-flow recipes [Zitolo, Proietti, Han, Yin]; N₂-flow recipes stay near 1 bar. The local p(N₂) in Ar is set by
  gases released from the precursor (N₂, NH₃, HCN) and is not known, so 10⁻²–10⁻⁴ bar is an assumption. Lower μ_N
  favours N loss (S2), assuming N recombination is not rate-limiting.
- **Loading:** pyrolysis keeps single atoms up to about 2–3 wt% [5, 8]; the dilute-site limit of the configurational
  entropy term is the right regime.
- **MoS2 as host (section 3b, 2026-12-03).** On MoS2 the metal binds host S, not N/O donors [45–51]. Enzyme first
  shells rich in Cys thiolate (hydrogenases) would map onto S-coordinated MoS2 sites more directly than onto
  N-doped graphene (idea, not tested). Hinnemann 2005 [45] is the closest "enzyme → material" precedent for HER,
  but there the MoS2 edge itself is the mimic, not a grafted atom.

## 6. Open checks

- ~~Full texts of He 2021 [11] (Co in situ XAS) and Li Jingkun 2020 [18] (gas-phase Fe)~~: read as submitted
  versions (OSTI). [11]: CoN₄ from ~700 °C, only CoN₄ at ≥ 800, kept to 1100 °C in vacuum, best ORR 900. [18]: Fe₁
  gas transport above 600 °C, non-contact pyrolysis at 1000 °C works (full text, checked 2026-12-08). Hold times of
  [11] are only in its SI (not read).
- Wang X. 2018 [10]: confirm the 800/900/1000 °C assignment in the paper itself (still secondary). SI closed
  (2026-12-08). The publisher page mentions a 1000 °C step and a second NH₃ step, so the CN trend may not be a pure
  T effect.
- ~~Krasheninnikov 2009 [24]: read the migration-barrier values for Co in SV/DV~~: Co@SV 3.2 eV; M@DV ~5 eV, no Co-specific value (full text, checked 2026-12-02; details in `method_validation_lit.md`).
- ~~Hold time at 1000 °C for the isolated Co atoms in [6]~~: 520 s (full text, checked 2026-12-02).
- ~~Yang Z. 2019 [9]: reconcile the Cu₂O vapour T in the abstract with the 1000 °C methods value~~: 1500 K in the
  abstract describes Cu₂O near its melting point; the synthesis runs at 1273 K = 1000 °C for 5 h (full text,
  checked 2026-12-08).
- ~~Recipes not yet found in open access: Co from dicyandiamide/g-C3N4~~: glucose + dicyandiamide + Co(NO₃)₂,
  900 °C, 2 h, Ar [62]; single Co only at the lowest feed. Also graphene oxide + CoCl₂, 900 °C, 1 h, Ar/NH₃ [63]
  (full text, checked 2026-12-08).
- NaCl-templated Co single-atom recipe: still not found in open access (two searches 2026-12-08; hits were Co NPs or
  Co nanosheets on NaCl templates, or Fe single atoms with NaCl sealing).
- PANI route (Wu 2011 [17]) and Lefèvre 2009 [16]: conditions not read.
- Temperature of the Ni NP drilling in Yang J. 2018 [21].
- Experimental Co detachment or migration energies from M–N–C sites: none found.
- ~~Site assignment method of Liang 2015 [3] not recorded here~~: indirect (no NPs in XRD/TEM/magnetism after
  leaching, EFTEM maps, SCN⁻ poisoning); no EXAFS or HAADF (full text, checked 2026-12-08).
- MoS2 (sections 3b, 3c): Deng 2015 [46] ESI not read; Pd(OAc)₂ amount in Luo 2018 [48] not given. Pattengale 2020
  [50] read 2026-12-03. Co–Mo–S phase of hydrotreating catalysts only from memory, no reference
  yet. No systematic search for N/O-donor sites on MoS2 or for single atoms on top of a molecular bottom layer;
  [52–55] are title/abstract-snippet level only.
- Autoclave-free routes (section 3c): SIs of Shi Y. 2020 [57] (ce-MoS2 preparation) and Liu H. 2020 [58] not read;
  dipping temperature in [58] not stated. Cu-intercalation lead not checked.
- Fe/Co/Ni on MoS2 (section 3c): SA Fe and SA Ni data of Qi 2019 [49] are only in its SI (Supplementary Figs
  15–25, 46), not read. Fe/Co/Ni single-atom evidence in Zhang Z. 2020 [59] (support, STEM) only in its SI, not read.

## 7. References

1. Proietti E. et al., Nat. Commun. 2, 416 (2011). doi:10.1038/ncomms1427
2. Fei H. et al., Nat. Commun. 6, 8668 (2015). doi:10.1038/ncomms9668
3. Liang H.-W. et al., Nat. Commun. 6, 7992 (2015). doi:10.1038/ncomms8992
4. Liu W. et al., Chem. Sci. 7, 5758–5764 (2016). doi:10.1039/c6sc02105k
5. Zitolo A. et al., Nat. Commun. 8, 957 (2017). doi:10.1038/s41467-017-01100-7
6. Zhang L. et al., Adv. Sci. 9, e2200592 (2022). doi:10.1002/advs.202200592
7. Han Z. et al., Adv. Sci. 10, e2206166 (2023). doi:10.1002/advs.202206166
8. Yin S. et al., Nat. Commun. 15, 6229 (2024). doi:10.1038/s41467-024-50629-x
9. Yang Z. et al., Nat. Commun. 10, 3734 (2019). doi:10.1038/s41467-019-11796-4
10. Wang X. et al., Angew. Chem. Int. Ed. 57, 1944–1948 (2018). doi:10.1002/anie.201712451
11. He Y. et al., Angew. Chem. Int. Ed. 60, 9516–9526 (2021). doi:10.1002/anie.202017288
12. Wang Q. et al., Sci. Bull. (2020). doi:10.1016/j.scib.2020.06.020
13. Wang Y. et al., Sci. Bull. (2019). doi:10.1016/j.scib.2019.06.012
14. Han A. et al., Adv. Mater. (2018). doi:10.1002/adma.201706508
15. Chen Y. et al., Chem. Asian J. 18, e202300679 (2023). doi:10.1002/asia.202300679
16. Lefèvre M. et al., Science 324, 71 (2009). doi:10.1126/science.1170051
17. Wu G. et al., Science 332, 443 (2011). doi:10.1126/science.1200832
18. Li J. et al., J. Am. Chem. Soc. 142, 1417–1423 (2020). doi:10.1021/jacs.9b11197
19. Zhou H. et al., Nat. Commun. 11, 335 (2020). doi:10.1038/s41467-019-14223-w
20. Wei S. et al., Nat. Nanotechnol. 13, 856–861 (2018). doi:10.1038/s41565-018-0197-9
21. Yang J. et al., Angew. Chem. Int. Ed. 57, 14095–14100 (2018). doi:10.1002/anie.201808049
22. Jones J. et al., Science 353, 150–154 (2016). doi:10.1126/science.aaf8800
23. Cao D. et al., J. Am. Chem. Soc. (2026). doi:10.1021/jacs.6c08417
24. Krasheninnikov A. V. et al., Phys. Rev. Lett. 102, 126807 (2009). doi:10.1103/PhysRevLett.102.126807
25. Tang Y. et al., J. Chem. Phys. 135, 224704 (2011). doi:10.1063/1.3666849
26. Yang W. et al., Phys. Chem. Chem. Phys. 22, 3983–3989 (2020). doi:10.1039/c9cp05349b
27. Lambie S. et al., Phys. Chem. Chem. Phys. 24, 98–111 (2021). doi:10.1039/d1cp05008g
28. Balderramas Morgan N. A. et al., Dalton Trans. 55, 13707–13719 (2026). doi:10.1039/d6dt01022a
29. Huang Z. et al., Nat. Commun. 11, 6373 (2020). doi:10.1038/s41467-020-20084-5
30. Li J. et al., Nat. Commun. 12, 6806 (2021). doi:10.1038/s41467-021-27143-5
31. Yan H. et al., J. Am. Chem. Soc. 137, 10484–10487 (2015). doi:10.1021/jacs.5b06485
32. Jiao L. et al., Nat. Mater. 20, 1385–1391 (2021). doi:10.1038/s41563-021-01030-2
33. Yin S. et al., Angew. Chem. Int. Ed. 63, e202404766 (2024). doi:10.1002/anie.202404766
34. Cheng X. et al., Adv. Mater. 37, e2501707 (2025). doi:10.1002/adma.202501707
35. Kaushik S. et al., Adv. Mater. 36, e2401163 (2024). doi:10.1002/adma.202401163
36. Zhang Z. et al., Nat. Commun. 11, 1215 (2020). doi:10.1038/s41467-020-14917-6
37. Liu P. et al., Science 352, 797–801 (2016). doi:10.1126/science.aaf5251
38. Yao Y. et al., Nat. Nanotechnol. 14, 851–857 (2019). doi:10.1038/s41565-019-0518-7
39. Peng Y. et al., Light Sci. Appl. 10, 168 (2021). doi:10.1038/s41377-021-00603-9
40. Luo Q. et al., Angew. Chem. Int. Ed. 64, e202413369 (2025). doi:10.1002/anie.202413369
41. Han G.-F. et al., Nat. Nanotechnol. 17, 403–407 (2022). doi:10.1038/s41565-022-01075-7
42. Zhang H. et al., ACS Appl. Mater. Interfaces 14, 53755–53760 (2022). doi:10.1021/acsami.2c14743
43. He X. et al., Nat. Commun. 13, 5721 (2022). doi:10.1038/s41467-022-33442-2
44. Gong X. et al., Angew. Chem. Int. Ed. 64, e202419374 (2025). doi:10.1002/anie.202419374
45. Hinnemann B. et al., J. Am. Chem. Soc. 127, 5308–5309 (2005). doi:10.1021/ja0504690
46. Deng J. et al., Energy Environ. Sci. 8, 1594–1601 (2015). doi:10.1039/C5EE00751H
47. Liu G. et al., Nat. Chem. 9, 810–816 (2017). doi:10.1038/nchem.2740
48. Luo Z. et al., Nat. Commun. 9, 2120 (2018). doi:10.1038/s41467-018-04501-4
49. Qi K. et al., Nat. Commun. 10, 5231 (2019). doi:10.1038/s41467-019-12997-7
50. Pattengale B. et al., Nat. Commun. 11, 4114 (2020). doi:10.1038/s41467-020-17904-z
51. Wu W. et al., J. Phys. Chem. C 127, 22629–22634 (2023). doi:10.1021/acs.jpcc.3c05761
52. Li G. et al., ACS Nano 14, 1707–1714 (2020). doi:10.1021/acsnano.9b07324
53. Wang C. et al., Nat. Commun. 13, 510 (2022). doi:10.1038/s41467-022-28116-y
54. Li W. et al., J. Am. Chem. Soc. 145, 4774–4783 (2023). doi:10.1021/jacs.2c13596
55. Montes-García V. et al., Chem. Sci. 13, 315–328 (2022). doi:10.1039/d1sc05836c
56. Shi J., Chem 2, 468–469 (2017), Preview of [47]. doi:10.1016/j.chempr.2017.03.005
57. Shi Y. et al., Nat. Commun. 11, 4558 (2020). doi:10.1038/s41467-020-18430-8
58. Liu H. et al., Sci. Adv. 6, eabc9308 (2020). doi:10.1126/sciadv.abc9308
59. Zhang Z. et al., Nat. Commun. 11, 1215 (2020). doi:10.1038/s41467-020-14917-6
60. Fu S. et al., Nat. Commun. 11, 2034 (2020). doi:10.1038/s41467-020-15877-7
61. Du Y. et al., Arab. J. Chem. 18, 2832024 (2025). doi:10.25259/AJC_283_2024
62. Zhang X. et al., Front. Chem. 9, 828964 (2022). doi:10.3389/fchem.2021.828964 (open access, PMC8844497)
63. Hu W. et al., Nat. Commun. 12, 1854 (2021). doi:10.1038/s41467-021-22122-2 (open access, PMC7994802)

Reviews:
- R1. Ji S. et al., Chem. Rev. 120, 11900–11955 (2020). doi:10.1021/acs.chemrev.9b00818
- R2. Kaiser S. K. et al., Chem. Rev. 120, 11703–11809 (2020). doi:10.1021/acs.chemrev.0c00576
- R3. Liu X. et al., Chem. Commun. 61, 1800–1817 (2025). doi:10.1039/d4cc05747c
- R4. Zhang J. et al., Chem. Rev. 126, 10752–10803 (2026). doi:10.1021/acs.chemrev.6c00352
- R5. Guo J. et al., RSC Adv. (2022). doi:10.1039/d2ra00657j
- R6. Wang J. et al., Adv. Mater. 30, e1801649 (2018). doi:10.1002/adma.201801649
- R7. Zhou B. et al., Small, e2501917 (2025). doi:10.1002/smll.202501917
- R8. "The rise of Single-Atom Catalysts", arXiv:2104.04370 (secondary source only).
