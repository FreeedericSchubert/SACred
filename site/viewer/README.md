# SACred viewer

3D viewer for the SACred Quantum ESPRESSO results: relaxed graphene single-atom sites (states, relaxation steps,
atomic magnetic moments, ΔG_H), the S3 Co-escape paths, the S1 vibrational modes, and drag-and-drop of pw.x outputs,
pp.x cube files (isosurface) and projwfc.x PDOS files.

Published build: https://claude.ai/artifact/PKbCxfssEVpWWtmhgGYE3J

## Use

```bash
../../../.venv/bin/python export.py      # pw.x outputs and data/*.csv -> public/data/ (run from site/viewer)
corepack npm install                      # npm via corepack (no global npm here)
corepack npm run dev                      # http://localhost:5178
corepack npm run artifact                 # dist/ and artifact.html (the page body the artifact publisher wraps)
```

To republish: publish `artifact.html` with `root` = `dist/` and every file under `dist/` except `index.html`
(the asset file names change with each build).

## Licence and attribution

GPL-3.0-or-later (`LICENSE`). The viewer components and file readers are taken from qe-wasm / Plane-Wave Lab by giac97,
https://github.com/giac97/qe-wasm (commit 5eb0ec1, GPL-3.0-or-later):

- `src/components/three-setup.js`, `Icon.jsx`, `Plot.jsx`: unchanged.
- `src/components/StructureView.jsx`: changed (per-atom colours `atomColors`, custom `legend`, atom index and
  `atomNote` on hover); marked in the file header.
- `src/qe/elements.js`, `isosurface.js`, `cube.js`, `projwfc.js`, `dos.js`, `parse.js`, `structure.js`: unchanged.
- `src/vendor.css`: theme variables and viewer classes extracted from qe-wasm's `web/src/styles.css`.

New: `export.py`, `src/App.jsx`, `src/main.jsx`, `src/styles.css`, `make_artifact.mjs`. The build ships source maps,
so the published page carries its full source.
