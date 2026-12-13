<p align="center"><img src="notebooks/assets/sacred_logo.webp" width="140" alt="SACred logo"></p>

# SACred: turning enzyme active sites into usable single-atom catalysts

**An agentic AI pipeline and open dataset.** Every transition-metal site in the Protein Data Bank is reduced to its
first coordination shell, rebuilt as a single-atom catalyst (SAC) site in graphene, MoS₂ or silica, screened with
GFN2-xTB and refined with DFT, for activity and for survival in synthesis.

- **Explore the results in your browser:** https://freeedericschubert.github.io/SACred/ (a marimo notebook running in
  WebAssembly; the first visit takes about a minute while Python loads)
- **Dataset:** Zenodo, [10.5281/zenodo.23580899](https://doi.org/10.5281/zenodo.23580899) (always the latest version; December 2026: [10.5281/zenodo.25160405](https://doi.org/10.5281/zenodo.25160405)): database, tables, ~18,000 DFT and ~5,000 xTB structures with energies and forces, stability results

> Hackathon release, October 2026; updated December 2026 with the pyrolysis-stability work and benchmarks. All results are preliminary drafts that need expert checking.

## Latest updates

- **2026-12-13** New Zenodo version with the stability results and all new DFT structures ([10.5281/zenodo.25160405](https://doi.org/10.5281/zenodo.25160405)).
- **2026-12-13** The results notebook has two new tabs: a **3D viewer** of all DFT structures (relaxation steps,
  magnetic moments, PDOS, metal-escape paths, vibrational modes) and **Benchmarks** (DFT against experiment and the
  survival test, read live from `data/`).
- **2026-12-13** Survival benchmark on four N₄ reference sites with known fate in pyrolysis (Co, Fe, Zn, Cu): all are
  stable against bulk metal by more than 1.1 eV, and N loss opens no exit either (`data/stability_b1.csv`,
  `data/stability_b1_s2.csv`), so these two tests alone do not separate sites that survive from those that fail.
  No carbide or nitride is a sink for Co (margin ≥ 1.21 eV, `data/stability_b4_sinks.csv`).
- **2026-12-12** DFT ΔG_H re-analysed with re-relaxed structures and the lowest bare reference: 122 sites, 35 within
  0.2 eV of the optimum with the metal still in its site (`data/paper/approach_dft_summary.csv`).
- **2026-12-12** The metal d-band (ε_d, d filling, moment; 66 sites with PDOS) does not predict ΔG_H across metals:
  leave-one-out RMSE 0.53–0.56 eV against 0.54 eV for the plain mean (`data/dband_test.csv`).
- **2026-12-10** Harmonic corrections for ΔG_H per H state: mean +0.21 eV instead of the usual +0.24 eV
  (`data/dgh_corr.csv`).
- **2026-12-08** The two Co sites studied for pyrolysis (Co–N₃C, Co–N₂OC) do not lose their metal by escape: barrier
  6.91 and 5.82 eV against a 5.03 eV gate for 5 h at 1050 °C (`data/stability_s3_gate.csv`).

## Why

Single-atom catalysts use every metal atom, but almost all of them are built from the same few sites (mostly a metal
held by four nitrogens), and many lose their metal during synthesis. Enzymes run hydrogen evolution, O₂ and CO₂
reduction and N₂ fixation on single metals held by many different first shells. SACred uses all of them as templates
and asks two questions per site: is it active, and can it be made?

## Pipeline

| Step | Code |
| --- | --- |
| PDB sweep: every metal site, its first coordination shell, mapping onto graphene single/double vacancies | `bio/pdb_sweep.py`, `bio/first_shell.py`, `bio/validate.py` |
| Mapping onto MoS₂ (metal on three S, S vacancy) and silica (siloxide O) | `bio/supports.py` |
| Graphene site builder (metal + N/S/O/C donors in a 6×6 cell) | `materials/graphene/sites.py` |
| GFN2-xTB funnel: ΔG_H, stability descriptors, O₂/CO₂/N₂ intermediates, supports | `screen/xtb_scan.py`, `screen/xtb_stability.py`, `screen/stability_descriptors.py`, `screen/xtb_reactions.py`, `screen/xtb_supports.py` |
| DFT (Quantum ESPRESSO, PBE-D3, GBRV 40/200 Ry): ΔG_H, formation energy and dissolution potential, ORR, operating conditions, escape paths | `dft/make_inputs.py`, `dft/qe.py`, `dft/curta/`, `dft/analyse.py`, `dft/orr.py`, `dft/conditions.py`, `dft/points.py` |
| Calibration of xTB against DFT (per-metal offsets, leave-one-out error) | `screen/calibrate.py` |
| Second coordination sphere and MD start structures for a MACE force field | `screen/second_sphere.py`, `screen/md_escape.py`, `data/md_start/` |
| MACE force field: MACE-MP-0 (small) fine-tuned on the DFT relaxation frames (Modal GPUs), held-out test | `ml/mace/`, `models/GrapheneSAC_v2_run-42.model`, `results/results/mace/` |
| MD at 1500 K (pyrolysis) and second-sphere optimisation with the force field | `md/`, `results/results/md_1500K/`, `scripts/` |
| Literature checks (OpenAlex/Europe PMC counts; Valency multi-agent screens, results in `data/literature_*.json`) | `lit/novelty.py` |
| Release database (SQLite, Parquet, CSV) and Zenodo package | `db/build.py`, `db/release.py`, `db/DATASHEET.md`, `db/SCHEMA.md` |
| Notebooks, website, figures | `notebooks/`, `site/`, `figures/` |

`dft/runs/` holds the Quantum ESPRESSO inputs of every structure; outputs and relaxation trajectories are in the
Zenodo record.

## Preliminary results

- 291,977 metal sites from the PDB; 1,155 graphene sites in the xTB funnel; 122 refined with DFT (72 picked, 50 drawn
  at random).
- **35 sites** bind hydrogen within 0.2 eV of the optimum in DFT with the metal still held by its donors (20 picked,
  15 random; `data/paper/approach_dft_summary.csv`); several have no earlier report.
- **Stability is the bottleneck:** most enzyme-like motifs would rather form metal particles; N and C donors hold the
  metal, S and O let it go. The pipeline ranks activity and stability together.
- **Validation:** our DFT reproduces the published O₂-reduction potential of Co–N₄ (0.93 V), and the screen
  independently finds Ni–N₃, which has been made and tested for H₂ evolution.
- **Synthesis:** MD with a MACE force field fine-tuned on our DFT at 1500 K: Zn–NS₂ starts losing its donors at 0.15 ps
  and has lost all of them by 0.25 ps, while Co–N₂OC keeps all four over 5 ps, as the escape barriers predicted.

## Pyrolysis stability (December 2026)

Most SACs are made by pyrolysis at 800–1000 °C. For two Co sites (Co–N₃C and Co–N₂OC in a double vacancy) and four
N₄ reference sites (Co, Fe, Zn, Cu) we ask whether the metal stays in place (plan: `paper/stability_plan.md`;
PBE-D3 with harmonic free energies and μ_M(T) from JANAF):

- Formation free energy against bulk metal over temperature (`data/stability_free_energy.csv`, `data/stability_b1.csv`):
  all four N₄ sites are stable against bulk metal by more than 1.1 eV, so ΔG_f alone does not separate sites known
  to survive from those known to fail; Zn can only leave as vapour at very low Zn pressure.
- N loss from the first shell (`data/stability_b1_s2.csv`) and carbide/nitride sinks (`data/stability_b4_sinks.csv`,
  margin ≥ 1.21 eV): neither opens an exit.
- Metal escape paths (`data/stability_s3_gate.csv`): 6.91 and 5.82 eV for the two Co sites, above the 5.03 eV gate.

## Force field and MD

`models/GrapheneSAC_v2_run-42.model` is MACE-MP-0 (small) fine-tuned on 9,413 DFT frames of our graphene sites
(motif-disjoint split; held-out test: energy RMSE 4.9 meV/atom, force RMSE 80 meV/Å, larger for some metals). The
1500 K runs (`md/run_1500K_modal.py`, `md/run_zn_bonded_modal.py`) are exploratory: one trajectory per site, different
run lengths and starting geometries, and the force field is not validated for metal-escape transition states. Read
`md/README.md`, `ml/README.md` and the READMEs in `results/results/` for provenance and known gaps before reusing
the numbers. The Modal launchers expect the model in a Modal volume.

## Notebooks

```bash
uv venv .venv && uv pip install --python .venv/bin/python marimo altair pandas pyarrow duckdb anywidget
.venv/bin/marimo run notebooks/sacred.py          # the results notebook (also on GitHub Pages)
.venv/bin/marimo run notebooks/sac_pitch.py       # the hackathon pitch
.venv/bin/marimo run notebooks/sac_explorer.py    # full explorer; needs the release database (python db/build.py)
```

`sacred.py` has three tabs: **Overview** (the story of the pipeline), **3D viewer** (all DFT sites with relaxation
steps, magnetic moments and PDOS, the escape paths and vibrational modes, drawn with
3Dmol.js) and **Benchmarks** (DFT against experiment and the survival benchmark, read live from
`data/`). Links: [3D viewer](https://freeedericschubert.github.io/SACred/?tab=viewer),
[Benchmarks](https://freeedericschubert.github.io/SACred/?tab=benchmarks). The viewer needs `anywidget`.

The explorer has a chat over the database (`db/ask.py`, Claude writes read-only SQL); it needs your own
`ANTHROPIC_API_KEY` in `notebooks/.env`, which git ignores.

## Running the pipeline

```bash
uv pip install --python .venv/bin/python gemmi ase numpy pandas requests matplotlib scipy tblite
.venv/bin/python bio/pdb_sweep.py && .venv/bin/python bio/first_shell.py
.venv/bin/python screen/xtb_scan.py scan && .venv/bin/python screen/xtb_scan.py table
.venv/bin/python dft/make_inputs.py graphene1      # Quantum ESPRESSO inputs; run them on your cluster (dft/curta/)
.venv/bin/python dft/analyse.py && .venv/bin/python screen/calibrate.py
.venv/bin/python db/build.py                       # release database
```

The DFT scripts were written for the FU Berlin HPC cluster Curta (SLURM); paths to pseudopotentials and the cluster
are set at the top of `dft/qe.py` and in `dft/sync.sh`.

## How we used AI

Claude Opus in Claude Code wrote and ran the pipeline, submitted and monitored the DFT runs and built the notebooks
and reports. Literature agents on Valency (Claude Haiku triage, Claude Sonnet judging, Claude Opus deep reads)
searched for reported SACs, benchmark data and synthesis problems. The MACE-MP-0 force field was fine-tuned on our
DFT frames. We set the questions, made the scientific decisions and checked the results.

## Licences

- Code: MIT (`LICENSE`).
- Dataset on Zenodo (database, tables, results): CC BY 4.0; structure files: CC0 1.0.
- Source structures from the wwPDB archive: CC0 1.0.

We thank the HPC service of FU Berlin for computing time on Curta.
