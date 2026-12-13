# Literature claims of the draft, checked against the cited papers

29 Oct 2026. Every citation in `paper/draft/sacred.tex` that carries a statement about the literature was checked
against the cited paper by three agents. Each agent read the full text where it is open (PubMed Central, arXiv, the
publisher's free-to-read page) and otherwise the abstract (PubMed, Crossref). Paywalled pages were not worked around.
For each claim the question was whether the paper supports the sentence *as worded*. Where it did not, the sentence
was reworded to what the paper supports (same day, draft and `refs.bib`).

## Claims

| Key | Claim in the draft (short) | Read | Verdict | Change |
|---|---|---|---|---|
| qiao2011 | SACs use every metal atom | abstract | partly: the paper says single atoms *maximise* atom efficiency | reworded: "maximise its atom efficiency" |
| zitolo2015 | M–N–C made SACs *practical*; FeN₄ reduces O₂ | abstract | partly: porphyrinic FeN₄ ORR sites yes, "practical" no | reworded: "serious candidates for Pt-free electrocatalysis: porphyrinic FeN₄" |
| fei2015 | Co on N-graphene evolves H₂ at low overpotential | full text + SI | supported (onset ≈ 30 mV) | none |
| fei2015 | Co–N₄ is "the most studied HER single-atom site" | full text + SI | not supported: no Co–N₄ assignment (EXAFS: N 4.6, O 0.9); the paper claims priority, not popularity | reworded: "our model of the Co–N sites of one of the first single-atom catalysts for hydrogen evolution" |
| bae2023 | narrow M–N₄ menu; metal loss during synthesis or operation; stability central | full text | partly: operando metal loss (dissolution, agglomeration) and stability as the next challenge yes; M–N₄ menu and synthesis no | M–N₄ part moved to cao2025; "during synthesis" dropped |
| ren2024 | same sentence | abstract | cannot tell | citation dropped |
| cao2025 (new) | M–N₄ is the conventional configuration; common variations remove an N, add another non-metal or a second metal | abstract (PubMed) | supported | added for the "narrow menu" sentence |
| lubitz2014 | hydrogenases: Ni and Fe sites with thiolates and CO/CN | metadata only | cannot tell (no open text) | narrowed to "[NiFe]- and [FeFe]-hydrogenases" ([Fe]-hydrogenase has no Ni or CN) |
| hoffman2014 | nitrogenase: sulfur-rich Mo/Fe cofactor | full text | supported (FeMo-co, MoFe₇S₉C) | none |
| huang2019 | heme-like Fe–N with/without axial ligand | full text | supported (FeN₅ with axial N against FeN₄) | none |
| xu2021 | same | abstract | supported (axial-ligand NG-Heme against G-Heme) | none |
| zhao2019 | same | abstract | cannot tell: single-Fe-atom enzyme mimic, no heme or N shell in the abstract | moved to "single-Fe-atom enzyme mimics" |
| xu2026 | porphyrin-like curvature | abstract | supported (curved MN₄ sites, inspired by porphyrinic motifs) | "of M–N₄ sites" added |
| cho2022 | systematic screen of metals and heteroatom coordinations, no biological shells | full text | supported (28 metals × B/N/O/P/S in DV, 700 sites) | none |
| li2025smtd | same | abstract | partly: metals and B/N co-dopants in graphyne | reworded: "metals and B/N co-dopants in graphyne" |
| boiko2023 | AI agents plan and run multi-step chemistry | full text | supported (Coscientist) | none |
| bran2024 | same | full text | supported (ChemCrow, RoboRXN) | none |
| zang2021 | Ni–N₃ made and tested for HER; oxidised, defective carbon | abstract | partly: oxidised Ni–N₃ *sites*, alkaline HER; no SV and no oxidised carbon in the abstract | reworded: "oxidised Ni–N₃ sites … alkaline hydrogen evolution … the experimental sites are oxidised" |
| li2020 | Co–N₃C known for O₂ reduction | abstract | supported (M–N₃C₁ with Fe, Co, Cu; Fe most active) | "has been reported for O₂ reduction, alongside more active Fe–N₃C sites" |
| li2026arxiv | caveat: C donors get hydrogenated | full text + SI | supported, for Ni sites only; C hydrogenation lowers the leaching energy | caveat stated explicitly, "(shown for Ni sites)" |
| meng2026 | caveat: the emptied vacancy binds H | abstract | supported at abstract level | caveat stated explicitly; **check the full text (below)** |
| yang2025 | Fe–N₄ at −0.18 eV, spin not stated | full text + ESI | supported; ESI Table S6 also gives Co–N₄ +0.05 eV (our value), spin not stated either | Co value added to the benchmark (`data/paper/benchmark_mn4.csv`, `paper/benchmark_mn4.md`, draft) |

The M–N₄ benchmark values (dobrota2022, fung2020, zhang2024, diliberto2021, hossain2019, yang2025) are documented value by
value in `paper/benchmark_mn4.md`; hossain2019 was read only as an abstract. The method and software citations (burley2021,
berman2000, wojdyr2022, bannwarth2019, larsen2017, norskov2004, norskov2005, smidstrup2014, giannozzi2009, giannozzi2017,
garrity2014, perdew1996, grimme2010, grimme2011, marzari1999, bengtsson1999, greeley2007, winther2019, batatia2022,
batatia2023, bennett2020curta) only name the method used; their bibliographic data were verified earlier.

Bibliography fixes: fei2015 author "Kim, Nam Dong" (was "Dong Kim, Nam"); li2025smtd volume 9, issue 10 added.
meng2026's DOI `10.1002/anie.3532397` is correct (Wiley's newer numeric format, registered at Crossref).

## To check by hand (library access)

1. **meng2026, full text.** How many H cap the emptied site, and is Co–N₄ stable at pH 0 near 0 V vs RHE in their
   Pourbaix diagram? Their abstract calls Co SACs stable over a wide pH and potential range, while our acid
   demetalation with two capping H is downhill for Co–N₄ (−1.02 eV at pH 0). This may be a difference in pH window,
   capping or reference states, or a real disagreement; the draft cites meng2026 for this very step.
2. **lubitz2014**: the [NiFe] and [FeFe] active-site sections.
3. **zang2021**: what is oxidised (O ligands or the Ni oxidation state) and in which defect the Ni–N₃ sits.
4. **li2020**: host geometry of the M–N₃C₁ sites.
5. The other claims read only as abstracts: qiao2011, zitolo2015, xu2021, zhao2019, xu2026, li2025smtd, cao2025.

## Follow-up outside the draft

The label "benchmark: Co-N4 is the most studied HER single-atom site" in `dft/batches.py` still reaches the run
metadata (`meta.json` of the Co–N₄ runs, also on Curta) and the `enzyme` column of `data/dgh_graphene.csv`. Change it
together with the next data refresh.

*Compiled with AI assistance; all outputs are drafts. The reworded sentences need the authors' check.*
