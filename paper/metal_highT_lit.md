# Metals at high temperature: how the free energy is modelled (literature, 2026-12-03)

Purpose: decide how μ_Co(T) of the Co metal reference enters ΔG_f(T) at 1073–1273 K (S1). Context: the harmonic
PBE-D3 μ_Co is 0.062 eV (1000 K) to 0.096 eV (1300 K) too high against JANAF (`data/bench_thermo_pbe_d3.csv`,
split in `data/co_mag_el_estimate.csv`).

Check levels: **full text** = the quoted passage was read in the paper; **abstract** = abstract or citing source
only (open); **secondary** = value quoted by another paper, original not read; **TDB** = value read from CALPHAD
database files that cite the source.

## Standard decomposition

F(V,T) = E_0K(V) + F_el(V,T) + F_vib(V,T) [quasiharmonic + anharmonic] + F_mag(V,T)
(Jung et al. 2022, full text; the same terms in Lizárraga et al. 2017).

## Sources and what they show

| Source | Point for us | Check |
|---|---|---|
| Lizárraga, Pan, Bergqvist, Holmström, Gercsi, Vitos, Sci. Rep. 7, 3778 (2017), doi:10.1038/s41598-017-03877-5 | Co hcp–fcc transition built up term by term: static + harmonic phonons (phonopy/VASP) 1274 K → + electronic 1057 K → + magnetic (Heisenberg Monte Carlo, transversal fluctuations) 975 K → + quasiharmonic 935 K → + longitudinal spin fluctuations 825 K (exp ≈ 700 K). Every term shifts Co free energies by meV/atom; magnetism alone does not drive the transition, phonons do. | full text |
| Zhang, Grabowski, Körmann, Freysoldt, Neugebauer, PRB 95, 165126 (2017), doi:10.1103/PhysRevB.95.165126 (open access) | Electronic free energy from finite-T DFT (self-consistent Fermi–Dirac), vs fixed-DOS and Sommerfeld approximations. Co at T_melt 1768 K, ideal lattice: −46 meV/atom (fcc, FM), −98 (fcc, NM), −112 (hcp, NM). Thermal vibrations change F_el by a few to a few tens of meV/atom. | full text (page extraction, Table II) |
| Glensk, Grabowski, Hickel, Neugebauer, PRL 114, 195901 (2015), doi:10.1103/PhysRevLett.114.195901 | fcc metals: anharmonic free energy is about half the magnitude of the quasiharmonic one; up to 25 meV (GGA) at T_melt; "local anharmonic" approximation from a few 0 K DFT calculations. | full text (two sentences) |
| Jung, Srinivasan, Forslund, Grabowski, npj Comput. Mater. (2022), doi:10.1038/s41524-022-00956-8, arXiv:2212.10385 | State of the art to T_melt (direct upsampling, thermodynamic integration, ML potentials). Even here, magnetic Ni uses "a thoroughly tested DFT-informed semi-empirical model"; it reproduces the C_p peak at T_C but not the small expansion anomaly. | full text (v2) |
| Dinsdale, CALPHAD 15, 317 (1991) (SGTE unary) | Inden/Hillert–Jarl magnetic term, G_mag = RT ln(β+1) g(τ), p = 0.28 for non-bcc phases (D = 2.342456517). Co hcp and fcc: T_C = 1396 K, β = 1.35. These are the values in `dft/co_mag_estimate.py`. | full text (equations); TDB (Co values, pycalphad-sandbox TDB files citing 91DIN/90DIN) |
| Eriksson, Wills, Wallace, PRB 46, 5221 (1992), doi:10.1103/PhysRevB.46.5221 | Electronic, quasiharmonic and anharmonic entropies of transition metals up to melting. | abstract |
| Campbell, Parker, Starr, Science 298, 811 (2002), doi:10.1126/science.1075094; Campbell & Sellers, Faraday Discuss. 162 (2013), doi:10.1039/C3FD00094J | Metal atoms in small supported particles are much less stable than in bulk; μ rises below ~6 nm, more than Gibbs–Thomson predicts. The 2013 abstract confirms the 6 nm onset and adds that μ falls as the adhesion energy to the support rises. Data are metal-vapour adsorption calorimetry on clean oxide surfaces in UHV, not carbon supports. | abstract (2013 abstract re-read 2026-12-08; no open full text) |
| Lanchester, Whitehead, Wells, Scurlock, J. Phys. F 5, 247 (1975), doi:10.1088/0305-4608/5/2/008 | Low-T calorimetry of an hcp Co single crystal, 0.3–4 K, fit C = γT + AT³ + BT⁻² plus a spin-wave term: γ = 4.46 ± 0.07 mJ/(mol K²) (abstract), 4.49 ± 0.06 with systematic error (sect. 3.1, p. 250). They quote Dixon et al., Proc. R. Soc. A 285, 561 (1965), doi:10.1098/rspa.1965.0125: 4.38 ± 0.01 (polycrystal, phase not stated). | full text (Lanchester); secondary (Dixon value, via Lanchester) |
| Ouyang, Liu, Li, JACS 135, 1760 (2013), doi:10.1021/ja3087054 | First-principles framework for reactant-induced ripening and disintegration of supported particles. The worked case is Rh/TiO₂(110) under CO; the monomers are metal–carbonyl complexes, not bare single atoms. | abstract (re-read 2026-12-08; no open full text) |

## Consequences for SACred (our reading, not from the papers)

1. **Two accepted routes for bulk Co.** (a) Ab initio route: quasiharmonic phonons + finite-T electronic DFT +
   anharmonic sampling + a semi-empirical magnetic model. This is several projects of work and still uses fitted
   magnetism. (b) Mixed route: DFT for the 0 K energy, experimental tables (JANAF/SGTE) for G(T) − H(0 K). For a
   reference phase, (b) is more accurate and costs nothing. Recommendation: (b) for bulk Co (as proposed in
   `paper/stability_plan.md`).
2. **The magnetic/electronic split in `data/co_mag_el_estimate.csv` is uncertain.** The Sommerfeld term with the
   experimental γ gives F_el(1768 K) = −γT²/2. With the primary calorimetry value γ = 4.38–4.49 mJ/(mol K²)
   (Lanchester 1975, full text; Dixon 1965 via Lanchester) this is −71 to −73 meV/atom. The 4.73 used so far
   (−77 meV/atom; in `dft/co_mag_estimate.py`) is 5–8 % too high and was not found in a primary source. Zhang 2017
   gives −46 meV/atom for FM fcc Co (ideal lattice) and about −100 meV/atom nonmagnetic. Near T_C the real value
   lies between the two. So the electronic share at 1300 K could be 0.025–0.05 eV rather than 0.044 eV. The total
   (0.06–0.10 eV) is fixed by JANAF; only the split is uncertain. Experimental γ also contains low-T
   electron–phonon mass enhancement that fades at high T (textbook point, not checked here).
   **Checked with DFT (2026-12-03, `data/el_fd.csv`):** Fermi–Dirac F_el of FM fcc Co at the S0 lattice is −13.6 /
   −22.8 meV/atom at 1000 / 1300 K and −42 meV extrapolated to 1768 K (Zhang 2017: −46). γ_DFT 2.6 mJ/(mol K²)
   (fcc). Electronic share 0.014 / 0.024 eV; the lattice part (0.043 / 0.059 eV) is the largest.
3. **Anharmonicity is small in our window.** Co T_melt = 1768 K, so 1073–1273 K is 0.61–0.72 T_melt. Glensk 2015
   gives up to 25 meV/atom at T_melt; anharmonic F grows roughly as T², so it is likely ≲ 10–13 meV/atom here
   (extrapolation, not from the paper).
4. **The site side needs the same terms where they do not cancel.** Harmonic phonons of Co and its neighbours
   (S1, as planned); electronic free energy of the site cell (cheap: Fermi–Dirac smearing at the physical T, as in
   Zhang 2017); spin entropy k ln(2S+1) for the local moment. JANAF cannot provide these.
5. **Bulk is the conservative sink.** During pyrolysis Co aggregates into nanoparticles, often carbon-encapsulated.
   Small particles have a higher μ_Co than bulk (Campbell 2002/2013, abstract), so leaving the site is less
   favourable than our bulk-referenced ΔG_f says. Using bulk μ_Co overstates the driving force for leaving. Say so in
   the paper. Caveat: Campbell's data are for metals on oxides; on carbon the size effect is not measured, and a
   Co particle that dissolves carbon (carbide) has a different μ_Co again.

## Open
- ~~Source for γ(Co) = 4.73 mJ/(mol K²) (Kittel-type table, not checked)~~: primary calorimetry gives 4.38–4.49,
  not 4.73 (Lanchester 1975, full text, checked 2026-12-08; Dixon 1965 secondary via Lanchester). 4.73 appears only
  in compilations (search snippet, not read). F_el(1768 K) becomes −71 to −73 meV/atom instead of −77; the
  Sommerfeld electronic share in `data/co_mag_el_estimate.csv` drops by ~6 % (0.044 → ~0.042 eV at 1300 K). The
  total is fixed by JANAF, and the Fermi–Dirac DFT check (`data/el_fd.csv`) already replaces this split.
  `dft/co_mag_estimate.py` changed to 4.46 and rerun 2026-12-08: Sommerfeld share 0.025 / 0.041 eV at 1000 / 1300 K
  (was 0.027 / 0.044), residual 0.032 / 0.041 eV.
- Campbell 2002 / 2013 and Ouyang 2013: full text not read; no open-access version found (Science, RSC and ACS
  pages closed, checked 2026-12-08). Abstracts re-read; rows above updated.
- Fermi–Dirac test done 2026-12-03 (`dft/el_fd.py`, `data/el_fd.csv`); site ΔF_el(site − empty) at 700–1300 K:
  Co-N3C −0.04 to −0.12 eV (stabilises), Co-N2OC −0.003 to +0.009 eV.
