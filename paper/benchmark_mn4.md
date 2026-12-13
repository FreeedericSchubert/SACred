# M–N₄ hydrogen adsorption: our DFT vs. published values

**Ours:** `data/dgh_graphene.csv`, motifs `*-N4:DV`, state `H_M` (H on the metal); the axial-NH₃ variant is left out.
Method (`dft/qe.py`, `dft/analyse.py`): PBE-D3(BJ), spin-polarised, GBRV ultrasoft pseudopotentials at 40/200 Ry,
6×6 cell, Γ-point relaxation followed by a 3×3×1 k SCF, ΔG_H = ΔE_H + 0.24 eV.
**Literature:** same model (metal in a graphene double vacancy with four pyridinic N), H on the metal unless noted.
Energies are in eV. Each value, with its method details, is one row of `data/paper/benchmark_mn4.csv`.

| Metal | Ours | Literature ΔG_H (source key) | Agreement |
|---|---|---|---|
| Co | +0.05 | +0.13 (hossain2019, abstract); ≈+0.15 (fung2020, Fig. 2); \|0.16\| (diliberto2021); +0.19 (zhang2024); +0.05 (yang2025, ESI Table S6)ᵇ; +0.61 (dobrota2022)ᵃ | Fair: H binds 0.08–0.14 eV more strongly than in the four consistent studies, as strongly as in yang2025ᵇ; same conclusion (close to thermoneutral) |
| Fe | +0.30 | +0.22 (dobrota2022); ≈+0.25 (fung2020, Fig. 2); +0.34 (zhang2024); −0.20 to +0.30 range for five metals including Fe (hossain2019, abstract); −0.18 (yang2025)ᵇ | Good: inside +0.22 to +0.34 |
| Ni | +1.58 | ≈+1.59 (fung2020, Fig. 2); \|1.61\| (diliberto2021); \|1.62\| (hossain2019, quoted in diliberto2021); +1.43 with H on C, not on Ni (dobrota2022); zhang2024 finds H prefers N or C and gives no Ni value | Good: within 0.04 eV of the values for H on Ni |

≈ means the value was read off a bar chart (±0.03 eV). |x| means magnitude only: the paper gives an overpotential η = |ΔG_H|/e and
prints no sign. dobrota2022 values are −e·E°, where E° is the H-deposition potential in their Table 2. ᵃ ᵇ outliers, see below.

## Assessment

Our Fe–N₄ (+0.30 eV) and Ni–N₄ (+1.58 eV) values fall inside the spread of published PBE and PBE-D3 values for H on the metal.
Every study except the Co outlier in dobrota2022 gives the order Co < Fe ≪ Ni.
In our setup H binds about 0.1 eV more strongly to Co–N₄ than in the four consistent studies (+0.13 to +0.19 eV). That gap is about
as large as the scatter among those studies, which use different codes and potentials (VASP-PAW in all of them, GBRV ultrasoft in
ours), cells from 4×4 to 7×7, no dispersion or D3, and different k meshes. It does not change the conclusion that Co–N₄ sits near the
volcano top. None of the sources we could read adds the fixed +0.24 eV; all compute zero-point energy and entropy from vibrational
frequencies. This adds some scatter, probably small for H on a metal and larger for H on C. None of them reports a Hubbard U, so +U
does not explain the differences.
The two outliers look method-specific:
- ᵃ The Co value of dobrota2022 (+0.61 eV) does not match the adsorption-energy table of the same paper. Applying the offset of its
  Fe, Mn, Rh and Ir rows to that table would put Co near 0 to +0.2 eV (our own check).
- ᵇ The Fe value of yang2025 (−0.18 eV) is the only negative one; its Co value (+0.05 eV, ESI Table S6) equals ours. Neither the
  paper nor its ESI states spin polarisation, which matters
  because Fe–N₄ is magnetic (2 μB on our bare site).

On Ni–N₄, dobrota2022 and zhang2024 find that H prefers a C or N neighbour over Ni, so our H_M state may not be the most stable H
position. Every reported position lies more than 1.4 eV above the optimum, though, so Ni–N₄ remains inactive. The running
convergence tests cover Co–N₂OC, Co–N₃C and Ni–N₃ only; a k-point and cell check on Co–N₄ itself would show whether the 0.1 eV Co
offset is numerical.

## Sources

- **fung2020**: V. Fung, G. Hu, Z. Wu, D. Jiang, *Descriptors for Hydrogen Evolution on Single Atom Catalysts in Nitrogen-Doped
  Graphene*, J. Phys. Chem. C 124, 19571–19578 (2020). doi:[10.1021/acs.jpcc.0c04432](https://doi.org/10.1021/acs.jpcc.0c04432).
  - Read: accepted manuscript on OSTI (ID 1657895). The exact values are in SI Table S1, which is not part of that version.
  - Method: VASP-PAW at 400 eV, PBE without stated dispersion, spin-polarised, 5×6 cell (54 C + 4 N + M), 3×3×1 k. ZPE is
    computed; the H₂ entropy comes from NIST.
- **dobrota2022**: A. S. Dobrota, N. V. Skorodumova, S. V. Mentus, I. A. Pašti, *Surface Pourbaix plots of M@N4-graphene
  single-atom electrocatalysts from density functional theory thermodynamic modeling*, Electrochim. Acta 412, 140155 (2022).
  doi:[10.1016/j.electacta.2022.140155](https://doi.org/10.1016/j.electacta.2022.140155).
  - Read: preprint arXiv:2111.14269v1.
  - Method: VASP-PAW at 600 eV, PBE-D3, spin-polarised, 4×4 cell, Γ-centred 10×10×1 k. ZPE and vibrational entropy come from
    constrained frequency calculations.
- **diliberto2021**: G. Di Liberto, L. A. Cipriano, G. Pacchioni, *Role of Dihydride and Dihydrogen Complexes in Hydrogen
  Evolution Reaction on Single-Atom Catalysts*, J. Am. Chem. Soc. 143, 20431–20441 (2021).
  doi:[10.1021/jacs.1c10470](https://doi.org/10.1021/jacs.1c10470).
  - Read: main text in PubMed Central (PMC8662730). The SI was not accessible.
  - Method (main text): VASP-PAW at 400 eV, PBE with Grimme dispersion. Spin, cell, k mesh and the ZPE/entropy term are given
    only in the SI.
- **hossain2019**: M. D. Hossain et al., *Rational Design of Graphene-Supported Single Atom Catalysts for Hydrogen Evolution
  Reaction*, Adv. Energy Mater. 9, 1803689 (2019). doi:[10.1002/aenm.201803689](https://doi.org/10.1002/aenm.201803689).
  - Read: abstract only (Crossref). The Ni magnitude is as quoted in diliberto2021.
  - Method: not checked (paywalled).
- **zhang2024**: C. Zhang et al., *High hydrogen evolution activities of dual-metal atoms incorporated N-doped graphenes achieved
  by coordination regulation*, J. Mater. Inf. 4, 1 (2024). doi:[10.20517/jmi.2023.34](https://doi.org/10.20517/jmi.2023.34).
  - Read: open-access HTML.
  - Method: VASP-PAW at 500 eV, PBE-D3, spin-polarised, 17.22 Å cell (7×7 equivalent), 2×2×1 k. ZPE and entropy come from
    frequency calculations.
- **yang2025**: H. Yang et al., *Enhancing HER performance via nitrogen defects: a comparative DFT study of Fe and Ru single-atom
  catalysts on graphene*, RSC Adv. 15, 7682–7692 (2025). doi:[10.1039/d4ra09113b](https://doi.org/10.1039/d4ra09113b).
  - Read: PubMed Central (PMC11891996).
  - Method: VASP-PAW at 500 eV, PBE-D3, 6×6 cell, 3×3×1 k. ZPE comes from frequencies and entropy from tables; spin polarisation
    is not stated.

**Not accessed (paywalled).** Each of these has a multi-metal M–N₄ set worth adding with library access:
- Xu et al., Nat. Catal. 1, 339 (2018), doi:[10.1038/s41929-018-0063-z](https://doi.org/10.1038/s41929-018-0063-z)
- Choi et al., ACS Catal. 8, 7517 (2018), doi:[10.1021/acscatal.8b00905](https://doi.org/10.1021/acscatal.8b00905)
- Zhou et al., Phys. Chem. Chem. Phys. 21, 3024 (2019), doi:[10.1039/c8cp06755d](https://doi.org/10.1039/c8cp06755d)
- Tan, Ji, Li, J. Phys. Chem. Lett. 13, 7036 (2022), doi:[10.1021/acs.jpclett.2c01288](https://doi.org/10.1021/acs.jpclett.2c01288)
- the full text of hossain2019

*Draft of 2026-10-28, compiled with AI assistance. Check every number against the original before it goes into the preprint.*
