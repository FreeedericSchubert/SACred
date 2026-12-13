// Projections of Kohn–Sham states on atomic orbitals, from projwfc.x (`filproj` file, full precision).

const L = ['s', 'p', 'd', 'f'];

/**
 * Parse `<filproj>.projwfc_up` (collinear runs).
 * @returns {{nk, nbnd, states: [{atom, species, label, l, m}], proj: number[][][]}} proj[state][k][band] = |<φ|ψ>|²
 */
export function readProjections(text) {
  const lines = text.split('\n');
  // "natomwfc nkstot nbnd" comes right before the "noncolin lspinorb" flags line
  const flags = lines.findIndex((l) => /^\s*[TF]\s+[TF]\s*$/.test(l));
  if (flags < 1) throw new Error('not a projwfc.x projection file');
  const [natomwfc, nk, nbnd] = lines[flags - 1].trim().split(/\s+/).map(Number);
  if (/^\s*T/.test(lines[flags])) throw new Error('non-collinear projections are not supported');
  const states = [], proj = [];
  let i = flags + 1;
  for (let s = 0; s < natomwfc; s++) {
    const f = lines[i++].trim().split(/\s+/);
    states.push({ atom: +f[1], species: f[2], label: f[3], l: +f[5], m: +f[6] });
    const p = Array.from({ length: nk }, () => new Array(nbnd).fill(0));
    for (let n = 0; n < nk * nbnd; n++) {
      const [k, b, v] = lines[i++].trim().split(/\s+/);
      p[k - 1][b - 1] = +v;
    }
    proj.push(p);
  }
  return { nk, nbnd, states, proj };
}

/**
 * Sum the projections into channels: by angular momentum ('l': Si s, Si p …, per species) or per atom ('atom').
 * @returns {[{label, l?, species, weight: number[][]}]} weight[k][band]
 */
export function channels({ states, proj, nk, nbnd }, by = 'l') {
  const groups = new Map();
  states.forEach((st, s) => {
    const key = by === 'atom' ? `${st.species}${st.atom}` : `${st.species} ${L[st.l]}`;
    if (!groups.has(key)) groups.set(key, { label: key, l: by === 'atom' ? undefined : st.l, species: st.species, weight: Array.from({ length: nk }, () => new Array(nbnd).fill(0)) });
    const g = groups.get(key);
    for (let k = 0; k < nk; k++) for (let b = 0; b < nbnd; b++) g.weight[k][b] += proj[s][k][b];
  });
  return [...groups.values()];
}
