# Future work (not needed for the preprint)

Publication plan of 28 Oct 2026:
- **Minimum milestone:** Blocks 0–3.
- **Conditional:** Block 4 only if spin sensitivity changes the conclusions; Block 5 only if Mo/W matter to the main
  argument.
- **Release:** as soon as the core claims hold, no placeholder remains, and the code and data match the paper.

Everything below waits until after the release, so it doesn't hold up the preprint.

| Item | What it would add | Size |
|---|---|---|
| E_f and U_diss for the 50 random-sample sites | tests the xTB stability descriptor on sites it did not pick | ~25 new metal-free references, ~500 core-h |
| Spin states (Block 4) | low- and high-spin starts for the Fe and Co sites; move into the paper only if Block 3 or the sample show spin trouble | ~550 core-h |
| Mo/W calibration anchors (Block 5) | Mo/W calibration error of 1.0–1.2 eV; needed only if Mo/W become part of the main argument | ~210 core-h |
| MD replicas | 3–5 seeds per site at 1500 K instead of one trajectory | a few GPU-hours |
| MACE on the escape paths | force-field energies against the 18 DFT single points that already exist along the Zn–NS₂ and Ni–NS₂ paths | minutes, needs `mace-torch` locally |
| Second coordination sphere, axial ligands beyond heme | the part of the enzyme shell the mapping leaves out | open |
| All d-block metals | the library code already supports them (`TRANSITION_METALS`) | xTB first |
| Synthesis | the sites that pass both filters, with experimental partners | open |
