// Density of states from k-resolved eigenvalues, with Gaussian broadening.
// Convention as in QE's dos.x (ngauss = 0): each state contributes exp(-((E-ε)/w)²) / (w√π),
// so `w` is QE's "degauss" (≈ 1.41 × the standard deviation), here in eV.

/**
 * @param {number[][]} eigs   eigenvalues (eV) per k-point
 * @param {number[]} weights  k-point weights summing to 1
 * @param {object} o          {width (eV), emin, emax, de (eV), spinFactor (2 unless spin-polarised),
 *                            proj: optional weight per state [k][band] (projected DOS, e.g. from projwfc.x)}
 * @returns {{e: number[], dos: number[], idos: number[]}} DOS in states/eV/cell, integrated DOS in states/cell
 */
export function gaussianDos(eigs, weights, { width = 0.1, emin, emax, de = 0.01, spinFactor = 2, proj } = {}) {
  const n = Math.floor((emax - emin) / de) + 1;
  const e = Array.from({ length: n }, (_, i) => emin + i * de);
  const dos = new Float64Array(n);
  const norm = 1 / (width * Math.sqrt(Math.PI));
  const reach = 6 * width;
  eigs.forEach((levels, k) => {
    const wk = weights[k] * spinFactor * norm;
    levels.forEach((eps, b) => {
      const pw = proj ? proj[k][b] : 1;
      if (!pw) return;
      const i0 = Math.max(0, Math.ceil((eps - reach - emin) / de));
      const i1 = Math.min(n - 1, Math.floor((eps + reach - emin) / de));
      for (let i = i0; i <= i1; i++) {
        const x = (e[i] - eps) / width;
        dos[i] += wk * pw * Math.exp(-x * x);
      }
    });
  });
  // integrated DOS: exact for the Gaussian (error function) rather than a Riemann sum,
  // so N(E) reaches the electron count even for coarse grids
  const idos = e.map((E) => {
    let s = 0;
    eigs.forEach((levels, k) => {
      levels.forEach((eps, b) => { s += weights[k] * spinFactor * (proj ? proj[k][b] : 1) * 0.5 * (1 + erf((E - eps) / width)); });
    });
    return s;
  });
  return { e, dos: Array.from(dos), idos };
}

/** Abramowitz–Stegun 7.1.26, |error| < 1.5e-7. */
export function erf(x) {
  const s = Math.sign(x);
  x = Math.abs(x);
  const t = 1 / (1 + 0.3275911 * x);
  const y = 1 - ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
  return s * y;
}

/** Value of a sampled function at E by linear interpolation. */
export function at(xs, ys, E) {
  if (E <= xs[0]) return ys[0];
  if (E >= xs[xs.length - 1]) return ys[ys.length - 1];
  const i = Math.floor((E - xs[0]) / (xs[1] - xs[0]));
  const t = (E - xs[i]) / (xs[i + 1] - xs[i]);
  return ys[i] * (1 - t) + ys[i + 1] * t;
}
