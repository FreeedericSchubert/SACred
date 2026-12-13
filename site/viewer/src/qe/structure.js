// Crystal structure from a pw.x input (for previewing before a run) or from
// parsed output. Everything is returned in Angstrom:
//   { cell: [[ax,ay,az],[bx,by,bz],[cx,cy,cz]], atoms: [{s, x, y, z}], periodic }
import { BOHR_ANG } from './parse.js';

const num = (s) => parseFloat(String(s).replace(/[dD]/, 'e'));

export function namelistValue(input, key) {
  const k = key.replace(/[()]/g, (c) => '\\' + c);
  const m = input.match(new RegExp(`(?:^|[\\s,])${k}\\s*=\\s*('[^']*'|"[^"]*"|[^,\\s/]+)`, 'im'));
  if (!m) return undefined;
  const v = m[1];
  if (/^['"]/.test(v)) return v.slice(1, -1);
  if (/^\.?(true|t)\.?$/i.test(v)) return true;
  if (/^\.?(false|f)\.?$/i.test(v)) return false;
  return num(v);
}

function card(input, name) {
  const re = new RegExp(`^\\s*${name}\\b[ \\t]*(?:[({]\\s*([\\w=. ]+?)\\s*[)}]|([A-Za-z_]+))?[^\\n]*\\n`, 'im');
  const m = input.match(re);
  if (!m) return null;
  const rest = input.slice(m.index + m[0].length).split('\n');
  const lines = [];
  for (const l of rest) {
    const t = l.replace(/[!#].*/, '').trim();
    if (!t) { if (lines.length) break; else continue; }
    if (/^(ATOMIC_SPECIES|ATOMIC_POSITIONS|K_POINTS|CELL_PARAMETERS|OCCUPATIONS|CONSTRAINTS|ATOMIC_FORCES|ADDITIONAL_K_POINTS|SOLVENTS|HUBBARD|&)/i.test(t)) break;
    lines.push(t);
  }
  return { units: (m[1] || m[2] || '').trim().toLowerCase(), lines };
}

/** Bravais lattice vectors (in units of a = celldm(1)) for the common ibrav values. */
function bravais(ibrav, c) {
  const [, b = 1, cc = 1, cosg = 0] = [null, c[2], c[3], c[4]];
  switch (ibrav) {
    case 1: return [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    case 2: return [[-0.5, 0, 0.5], [0, 0.5, 0.5], [-0.5, 0.5, 0]];
    case 3: return [[0.5, 0.5, 0.5], [-0.5, 0.5, 0.5], [-0.5, -0.5, 0.5]];
    case -3: return [[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]];
    case 4: return [[1, 0, 0], [-0.5, Math.sqrt(3) / 2, 0], [0, 0, cc]];
    case 6: return [[1, 0, 0], [0, 1, 0], [0, 0, cc]];
    case 8: return [[1, 0, 0], [0, b, 0], [0, 0, cc]];
    case 12: return [[1, 0, 0], [b * cosg, b * Math.sqrt(1 - cosg * cosg), 0], [0, 0, cc]];
    case 14: {
      // celldm(4..6) = cos(bc), cos(ac), cos(ab)
      const [cbc, cac, cab] = [c[4] ?? 0, c[5] ?? 0, c[6] ?? 0];
      const sg = Math.sqrt(1 - cab * cab);
      const v3 = [cc * cac, cc * (cbc - cac * cab) / sg, 0];
      v3[2] = cc * Math.sqrt(1 + 2 * cbc * cac * cab - cbc * cbc - cac * cac - cab * cab) / sg;
      return [[1, 0, 0], [b * cab, b * sg, 0], v3];
    }
  }
  return null;
}

const scale = (v, s) => v.map((x) => x * s);

/** Structure preview from input text. Returns null when the lattice is not supported here. */
export function structureFromInput(input) {
  try {
    const ibrav = namelistValue(input, 'ibrav') ?? 0;
    const celldm = [];
    for (let i = 1; i <= 6; i++) celldm[i] = namelistValue(input, `celldm(${i})`);
    const A = namelistValue(input, 'A');
    let alatBohr = celldm[1] ?? (A ? A / BOHR_ANG : null);
    if (A && celldm[1] == null) {
      const B = namelistValue(input, 'B'), C = namelistValue(input, 'C');
      celldm[2] = B ? B / A : celldm[2];
      celldm[3] = C ? C / A : celldm[3];
      celldm[4] = namelistValue(input, 'cosAB') ?? celldm[4];
    }
    let cell;
    if (ibrav === 0) {
      const c = card(input, 'CELL_PARAMETERS');
      if (!c || c.lines.length < 3) return null;
      const v = c.lines.slice(0, 3).map((l) => l.split(/\s+/).slice(0, 3).map(num));
      const u = c.units || 'alat';
      if (u.startsWith('bohr')) cell = v.map((r) => scale(r, BOHR_ANG));
      else if (u.startsWith('angstrom')) cell = v;
      else {
        const m = u.match(/alat\s*=\s*([\d.]+)/);
        if (m) alatBohr = num(m[1]);
        cell = v.map((r) => scale(r, alatBohr * BOHR_ANG));
      }
    } else {
      const v = bravais(ibrav, celldm);
      if (!v || !alatBohr) return null;
      cell = v.map((r) => scale(r, alatBohr * BOHR_ANG));
    }
    const p = card(input, 'ATOMIC_POSITIONS');
    if (!p) return null;
    const units = p.units || 'alat';
    const atoms = p.lines.map((l) => {
      const f = l.split(/\s+/);
      return toAngstrom({ s: f[0], x: num(f[1]), y: num(f[2]), z: num(f[3]) }, units, cell, alatBohr);
    });
    const kp = card(input, 'K_POINTS');
    const isolated = kp && /gamma/i.test(kp.units) && namelistValue(input, 'assume_isolated');
    return { cell, atoms, periodic: !isolated };
  } catch {
    return null;
  }
}

function toAngstrom(a, units, cell, alatBohr) {
  if (units.startsWith('crystal')) {
    const [u, v, w] = [a.x, a.y, a.z];
    return { s: a.s, x: u * cell[0][0] + v * cell[1][0] + w * cell[2][0], y: u * cell[0][1] + v * cell[1][1] + w * cell[2][1], z: u * cell[0][2] + v * cell[1][2] + w * cell[2][2] };
  }
  const f = units.startsWith('bohr') ? BOHR_ANG : units.startsWith('angstrom') ? 1 : alatBohr * BOHR_ANG;
  return { s: a.s, x: a.x * f, y: a.y * f, z: a.z * f };
}

/** Structure(s) from parsed pw.x output: the initial geometry followed by every relaxation step. */
export function structuresFromRun(r, periodic = true) {
  if (!r.at || !r.alat || !r.tau) return [];
  const a = r.alat * BOHR_ANG;
  const cell0 = r.at.map((v) => scale(v, a));
  const out = [{ cell: cell0, atoms: r.tau.map((t) => ({ s: t.s, x: t.x * a, y: t.y * a, z: t.z * a })), periodic }];
  r.trajectory.forEach((step, i) => {
    let cell = out[out.length - 1].cell;
    const ct = r.cellTrajectory[i];
    if (ct) {
      const m = ct.units.match(/alat\s*=\s*([\d.]+)/);
      const f = /bohr/i.test(ct.units) ? BOHR_ANG : /angstrom/i.test(ct.units) ? 1 : (m ? num(m[1]) : r.alat) * BOHR_ANG;
      cell = ct.v.map((v) => scale(v, f));
    }
    out.push({ cell, atoms: step.atoms.map((at) => toAngstrom(at, step.units, cell, r.alat)), periodic });
  });
  return out;
}
