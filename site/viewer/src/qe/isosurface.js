// Isosurface of a periodic scalar field on a cube grid, by marching tetrahedra (each grid cell split into six
// tetrahedra around its main diagonal: no ambiguous cases, any cell shape). Triangles face towards lower values.

const CORNERS = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
const TETS = [[0, 5, 1, 6], [0, 1, 2, 6], [0, 2, 3, 6], [0, 3, 7, 6], [0, 7, 4, 6], [0, 4, 5, 6]];

/**
 * @param cube  {n, axes, origin, data} as from readCube (lengths in bohr)
 * @param iso   isovalue
 * @returns Float32Array of triangle vertices (x, y, z in bohr), 9 numbers per triangle, covering one cell
 */
export function isosurface({ n, axes, origin, data }, iso) {
  const [n0, n1, n2] = n;
  const at = (i, j, k) => data[((i % n0) * n1 + (j % n1)) * n2 + (k % n2)];
  const pos = (i, j, k) => [0, 1, 2].map((d) => origin[d] + i * axes[0][d] + j * axes[1][d] + k * axes[2][d]);
  const out = [];
  const cut = (p, v, a, b) => { const t = (iso - v[a]) / (v[b] - v[a]); return [0, 1, 2].map((d) => p[a][d] + t * (p[b][d] - p[a][d])); };
  const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const emit = (tri, inside, outside) => {
    // orient: normal points from the high side (inside) to the low side
    const u = sub(tri[1], tri[0]), w = sub(tri[2], tri[0]);
    const nrm = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]];
    const dir = sub(outside, inside);
    if (nrm[0] * dir[0] + nrm[1] * dir[1] + nrm[2] * dir[2] < 0) [tri[1], tri[2]] = [tri[2], tri[1]];
    for (const p of tri) out.push(p[0], p[1], p[2]);
  };
  const cv = new Array(8), cp = new Array(8);
  for (let i = 0; i < n0; i++) for (let j = 0; j < n1; j++) for (let k = 0; k < n2; k++) {
    let above = 0;
    for (let c = 0; c < 8; c++) { const [a, b, d] = CORNERS[c]; cv[c] = at(i + a, j + b, k + d); if (cv[c] > iso) above++; }
    if (above === 0 || above === 8) continue;
    for (let c = 0; c < 8; c++) { const [a, b, d] = CORNERS[c]; cp[c] = pos(i + a, j + b, k + d); }
    for (const t of TETS) {
      const v = t.map((c) => cv[c]), p = t.map((c) => cp[c]);
      const ins = [0, 1, 2, 3].filter((q) => v[q] > iso), outs = [0, 1, 2, 3].filter((q) => v[q] <= iso);
      if (ins.length === 0 || ins.length === 4) continue;
      if (ins.length === 1 || ins.length === 3) {
        const [lone, others, inside] = ins.length === 1 ? [ins[0], outs, true] : [outs[0], ins, false];
        const tri = others.map((o) => cut(p, v, lone, o));
        emit(tri, inside ? p[lone] : p[others[0]], inside ? p[others[0]] : p[lone]);
      } else {
        const [a, b] = ins, [c, d] = outs;
        const q = [cut(p, v, a, c), cut(p, v, a, d), cut(p, v, b, d), cut(p, v, b, c)];
        emit([q[0], q[1], q[2]], p[a], p[c]);
        emit([q[0], q[2], q[3]], p[a], p[c]);
      }
    }
  }
  return new Float32Array(out);
}
