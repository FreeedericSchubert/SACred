// Gaussian cube files (pp.x output_format = 6): a scalar field on a periodic grid spanning the cell.

/**
 * @returns {{atoms: [{Z, pos}], origin: number[], axes: number[][], n: number[], cell: number[][], data: Float32Array}}
 *   lengths in bohr; axes[i] = step along grid direction i, cell[i] = n[i] * axes[i]; data[(i * n1 + j) * n2 + k]
 */
export function readCube(text) {
  const lines = text.split('\n');
  const nums = (l) => l.trim().split(/\s+/).map(Number);
  const [nat0, ...origin] = nums(lines[2]);
  const nat = Math.abs(nat0);
  const n = [], axes = [];
  for (let i = 0; i < 3; i++) {
    const [ni, ...v] = nums(lines[3 + i]);
    n.push(ni);
    axes.push(v);
  }
  const atoms = lines.slice(6, 6 + nat).map((l) => { const f = nums(l); return { Z: f[0], pos: f.slice(2, 5) }; });
  const total = n[0] * n[1] * n[2];
  const data = new Float32Array(total);
  let m = 0;
  for (let i = 6 + nat + (nat0 < 0 ? 1 : 0); i < lines.length && m < total; i++) {
    for (const t of lines[i].trim().split(/\s+/)) if (t) data[m++] = parseFloat(t.replace(/[dD]/, 'e'));
  }
  if (m !== total) throw new Error(`cube file: ${m} values, expected ${total}`);
  return { atoms, origin, axes, n, cell: axes.map((a, i) => a.map((x) => x * n[i])), data };
}

/** Volume of one grid cell (bohr³). */
export const voxel = ({ axes: [a, b, c] }) => Math.abs(
  a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]));

/** Fractional coordinates (in units of the cell) of a Cartesian point. */
function fractional(cube, r) {
  const [a, b, c] = cube.cell;
  const d = [r[0] - cube.origin[0], r[1] - cube.origin[1], r[2] - cube.origin[2]];
  const det = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
  // Cramer's rule for d = s a + t b + u c
  const tri = (x, y, z) => x[0] * (y[1] * z[2] - y[2] * z[1]) - x[1] * (y[0] * z[2] - y[2] * z[0]) + x[2] * (y[0] * z[1] - y[1] * z[0]);
  return [tri(d, b, c) / det, tri(a, d, c) / det, tri(a, b, d) / det];
}

/** Value at a Cartesian point (bohr), periodic trilinear interpolation. */
export function sample(cube, r) {
  const { n, data } = cube;
  const f = fractional(cube, r).map((x, i) => (((x * n[i]) % n[i]) + n[i]) % n[i]);
  const i0 = f.map(Math.floor), t = f.map((x, i) => x - i0[i]);
  let v = 0;
  for (let di = 0; di < 2; di++) for (let dj = 0; dj < 2; dj++) for (let dk = 0; dk < 2; dk++) {
    const i = (i0[0] + di) % n[0], j = (i0[1] + dj) % n[1], k = (i0[2] + dk) % n[2];
    const w = (di ? t[0] : 1 - t[0]) * (dj ? t[1] : 1 - t[1]) * (dk ? t[2] : 1 - t[2]);
    v += w * data[(i * n[1] + j) * n[2] + k];
  }
  return v;
}
