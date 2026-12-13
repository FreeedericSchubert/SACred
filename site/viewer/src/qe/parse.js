// Incremental parser for pw.x standard output.

export const RY_EV = 13.605693122994;
export const BOHR_ANG = 0.529177210903;

const num = (s) => parseFloat(s.replace(/[dD]/, 'e'));
const floats = (s) => (s.match(/-?\d+\.\d+(?:[eEdD][-+]?\d+)?/g) || []).map(num);

export function newRun() {
  return {
    iterations: [],      // {n, cycle, energy?, accuracy?, harris?, diag?: [{ethr, avg}], lowered?}  (energies in Ry)
    scf: [],             // converged scf cycles: {energy, iters, fermi?, homo?, lumo?}
    cycle: 0,
    energy: null, fermi: null, homo: null, lumo: null,
    force: null, forces: [], pressure: null, stress: null,
    alat: null, at: null, tau: null, species: null,
    nelec: null, nbnd: null, nks: null, npw: null, ecutwfc: null,
    trajectory: [],      // {units, atoms: [{s, x, y, z}], energy?}
    cellTrajectory: [],
    bands: null,         // {k: [[kx,ky,kz]...], e: [[...]...]}  eigenvalues in eV
    klist: null,         // irreducible k-points as printed: [{k: [kx,ky,kz] (2π/alat, Cartesian), w}]
    atomForces: null,    // [[fx,fy,fz]] Ry/bohr, last "Forces acting on atoms" block
    masses: {},          // species label → mass (amu) as used by pw.x
    dipole: null,        // [μx, μy, μz] (Debye), last Makov–Payne block (assume_isolated = 'makov-payne')
    md: [],              // molecular dynamics steps: {ekin, econst, temperature} (Ry, K)
    magnetization: null, absMagnetization: null,
    bfgsConverged: false, finalEnergy: null,
    errors: [], warnings: [], wall: null, cpu: null, done: false,
    _mode: null, _buf: null,
  };
}

/** Feed one line; returns true if something plot-relevant changed. */
export function feed(r, line) {
  // multi-line blocks first
  if (r._mode) return block(r, line);

  let m;
  if ((m = line.match(/^\s+iteration #\s*(\d+)/))) {
    const n = +m[1];
    if (n === 1) r.cycle++;
    r.iterations.push({ n, cycle: r.cycle });
    return true;
  }
  if ((m = line.match(/^\s+total energy\s+=\s+(\S+)\s+Ry/))) {
    const it = r.iterations[r.iterations.length - 1];
    if (it) it.energy = num(m[1]);
    return true;
  }
  // Davidson / CG passes of this iteration: {ethr, avg} (two when the first threshold was too large)
  if ((m = line.match(/^\s+ethr =\s*(\S+),\s+avg # of iterations =\s*(\S+)/))) {
    const it = r.iterations[r.iterations.length - 1];
    if (it) (it.diag ??= []).push({ ethr: num(m[1]), avg: num(m[2]) });
    return true;
  }
  if (/^\s+Threshold \(ethr\) on eigenvalues was too large/.test(line)) {
    const it = r.iterations[r.iterations.length - 1];
    if (it) it.lowered = true;
    return true;
  }
  if ((m = line.match(/^\s+Harris-Foulkes estimate\s+=\s+(\S+)\s+Ry/))) {
    const it = r.iterations[r.iterations.length - 1];
    if (it) it.harris = num(m[1]);
    return true;
  }
  if ((m = line.match(/^\s+estimated scf accuracy\s+[<=]\s+(\S+)\s+Ry/))) {
    const it = r.iterations[r.iterations.length - 1];
    if (it) it.accuracy = num(m[1]);
    return true;
  }
  if ((m = line.match(/^!\s+total energy\s+=\s+(\S+)\s+Ry/))) {
    r.energy = num(m[1]);
    const iters = r.iterations.filter((i) => i.cycle === r.cycle).length;
    r.scf.push({ energy: r.energy, iters });
    return true;
  }
  if ((m = line.match(/the Fermi energy is\s+(\S+)\s+ev/))) { r.fermi = num(m[1]); last(r.scf).fermi = r.fermi; return true; }
  if ((m = line.match(/highest occupied, lowest unoccupied level \(ev\):\s+(\S+)\s+(\S+)/))) {
    r.homo = num(m[1]); r.lumo = num(m[2]); Object.assign(last(r.scf), { homo: r.homo, lumo: r.lumo }); return true;
  }
  if ((m = line.match(/highest occupied level \(ev\):\s+(\S+)/))) { r.homo = num(m[1]); last(r.scf).homo = r.homo; return true; }
  if ((m = line.match(/^\s+Total\s+\S+\s+\S+\s+\S+ au \(Ha\),\s+(\S+)\s+(\S+)\s+(\S+) Debye/))) { r.dipole = [num(m[1]), num(m[2]), num(m[3])]; return false; }
  if ((m = line.match(/Total force =\s+(\S+)/))) { r.force = num(m[1]); r.forces.push(r.force); return true; }
  if ((m = line.match(/total\s+stress\s+\(Ry\/bohr\*\*3\).*P=\s*(\S+)/))) { r.pressure = num(m[1]); r._mode = 'stress'; r._buf = []; return true; }
  if ((m = line.match(/lattice parameter \(alat\)\s+=\s+(\S+)/))) { r.alat = num(m[1]); return false; }
  if ((m = line.match(/number of electrons\s+=\s+(\S+)/))) { r.nelec = num(m[1]); return false; }
  if ((m = line.match(/number of Kohn-Sham states=\s+(\d+)/))) { r.nbnd = +m[1]; return false; }
  if ((m = line.match(/number of k points=\s+(\d+)/))) {
    r.nks = +m[1];
    if (!r.klist) { r._mode = 'klist'; r._buf = []; }   // the first (Cartesian) list only
    return false;
  }
  if ((m = line.match(/kinetic-energy cutoff\s+=\s+(\S+)/))) { r.ecutwfc = num(m[1]); return false; }
  if ((m = line.match(/Parallelization info|G-vector sticks info/))) { r._mode = 'sticks'; return false; }
  if (/crystal axes: \(cart. coord. in units of alat\)/.test(line)) { r._mode = 'axes'; r._buf = []; return false; }
  if (/site n\.\s+atom\s+positions \(alat units\)/.test(line)) { r._mode = 'tau'; r._buf = []; return false; }
  if ((m = line.match(/^ATOMIC_POSITIONS\s*\(?\s*(\w+)?/))) { r._mode = 'pos'; r._buf = { units: (m[1] || 'alat').toLowerCase(), atoms: [] }; return false; }
  if ((m = line.match(/^CELL_PARAMETERS\s*\(?\s*([^)]*)\)?/))) { r._mode = 'cell'; r._buf = { units: m[1].trim(), v: [] }; return false; }
  if (/End of (self-consistent|band structure) calculation/.test(line)) { r.bands = { k: [], e: [] }; r._mode = 'bands'; r._buf = null; return false; }
  if (/bfgs converged/.test(line)) { r.bfgsConverged = true; return true; }
  if ((m = line.match(/^\s+Final (?:enthalpy|energy)\s+=\s+(\S+)/))) { r.finalEnergy = num(m[1]); return true; }
  if ((m = line.match(/Error in routine\s+(\S+)\s+\((\s*-?\d+)\)/))) { r._mode = 'error'; r._buf = m[1]; return true; }
  if ((m = line.match(/^\s+Message from routine (\S+):/))) { r._mode = 'warning'; r._buf = m[1]; return false; }
  if (/Forces acting on atoms/.test(line)) { r._mode = 'forces'; r._buf = []; return false; }
  if ((m = line.match(/^\s+(\S+)\s+\d+\.\d+\s+(\d+\.\d+)\s+\S+\s*\(\s*\d+\.\d+\)\s*$/))) { r.masses[m[1]] = num(m[2]); return false; }
  if ((m = line.match(/^\s+kinetic energy \(Ekin\)\s+=\s+(\S+)\s+Ry/))) { r.md.push({ ekin: num(m[1]) }); return true; }
  if ((m = line.match(/^\s+temperature\s+=\s+(\S+)\s+K/)) && r.md.length) { r.md[r.md.length - 1].temperature = num(m[1]); return true; }
  if ((m = line.match(/^\s+Ekin \+ Etot \(const\)\s+=\s+(\S+)\s+Ry/)) && r.md.length) { r.md[r.md.length - 1].econst = num(m[1]); r.md[r.md.length - 1].etot = r.energy; return true; }
  if ((m = line.match(/^\s+total magnetization\s+=\s+(\S+)/))) { r.magnetization = num(m[1]); return false; }
  if ((m = line.match(/^\s+absolute magnetization\s+=\s+(\S+)/))) { r.absMagnetization = num(m[1]); return false; }
  if ((m = line.match(/^\s+PWSCF\s+:\s+(.*)CPU\s+(.*)WALL/))) { r.cpu = m[1].trim(); r.wall = m[2].trim(); return false; }
  if (/JOB DONE/.test(line)) { r.done = true; return true; }
  return false;
}

function last(arr) { return arr[arr.length - 1] || {}; }

function block(r, line) {
  const t = line.trim();
  switch (r._mode) {
    case 'sticks':
      if (/^Sum\s/.test(t)) {
        const v = t.split(/\s+/).map(Number);
        r.npw = v[v.length - 1];
        r._mode = null;
      }
      return false;
    case 'forces': {
      const m = line.match(/atom\s+\d+ type\s+\d+\s+force =\s+(\S+)\s+(\S+)\s+(\S+)/);
      if (m) { r._buf.push([num(m[1]), num(m[2]), num(m[3])]); return false; }
      if (r._buf.length) { r.atomForces = r._buf; r._mode = null; }
      return false;
    }
    case 'klist': {
      const m = line.match(/^\s+k\(\s*\d+\) = \(\s*(.*?)\), wk =\s*(\S+)/);
      if (m) { r._buf.push({ k: floats(m[1]), w: parseFloat(m[2]) }); return false; }
      if (/Number of k-points >= 100/.test(line)) { r.klist = []; r._mode = null; return false; }   // not printed
      if (r._buf.length && !t) { r.klist = r._buf; r._mode = null; }
      return false;
    }
    case 'axes': {
      const m = t.match(/a\(\d\) = \(\s*(.*)\)/);
      if (m) r._buf.push(floats(m[1]));
      if (r._buf.length === 3) { r.at = r._buf; r._mode = null; }
      return false;
    }
    case 'tau': {
      const m = t.match(/^\d+\s+(\S+)\s+tau\(\s*\d+\) = \(\s*(.*)\)/);
      if (m) { r._buf.push({ s: m[1], ...xyz(floats(m[2])) }); return false; }
      if (r._buf.length) { r.tau = r._buf; r._mode = null; }
      return false;
    }
    case 'pos': {
      const p = t.split(/\s+/);
      if (t && p.length >= 4 && !isNaN(num(p[1]))) { r._buf.atoms.push({ s: p[0], x: num(p[1]), y: num(p[2]), z: num(p[3]) }); return false; }
      if (r._buf.atoms.length) {
        // pw.x repeats the last geometry between "Begin/End final coordinates"
        const prev = r.trajectory[r.trajectory.length - 1];
        const same = prev && prev.atoms.every((a, i) => a.x === r._buf.atoms[i].x && a.y === r._buf.atoms[i].y && a.z === r._buf.atoms[i].z);
        if (!same) r.trajectory.push(r._buf);
        r._mode = null;
        return true;
      }
      return false;
    }
    case 'cell': {
      const v = floats(t);
      if (v.length === 3) r._buf.v.push(v);
      if (r._buf.v.length === 3) { r.cellTrajectory.push(r._buf); r._mode = null; }
      return false;
    }
    case 'stress': {
      const v = floats(t);
      if (v.length === 6) r._buf.push(v.slice(3));
      if (r._buf.length === 3) { r.stress = r._buf; r._mode = null; }
      return false;
    }
    case 'bands': {
      let m;
      if ((m = line.match(/^\s+k =\s*(.*?)\s*\(\s*\d+ PWs\)\s+bands \(ev\):/))) {
        r.bands.k.push(floats(m[1]));
        r._buf = [];
        r.bands.e.push(r._buf);
        return false;
      }
      if (/occupation numbers/.test(line)) { r._buf = null; return false; }
      if (/the Fermi energy|highest occupied|Writing|total energy|^\s*!/.test(line) || /End of /.test(line)) {
        r._mode = null;
        return feed(r, line);
      }
      if (r._buf && t) r._buf.push(...floats(t));
      return false;
    }
    case 'error':
      if (t && !/^%+$/.test(t)) { r.errors.push(`${r._buf}: ${t}`); r._mode = null; }
      return true;
    case 'warning':
      if (t) { r.warnings.push(`${r._buf}: ${t}`); r._mode = null; }
      return false;
  }
  r._mode = null;
  return false;
}

const xyz = ([x, y, z]) => ({ x, y, z });
