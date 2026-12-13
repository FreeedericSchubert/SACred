// Jmol-style colours and covalent radii (Å, Cordero et al. 2008) used for drawing, bond detection and
// starting-geometry guesses. Not reference data shown to students.
const DATA = {
  H: ['#f4f4f4', 0.31], He: ['#d9ffff', 0.28], Li: ['#cc80ff', 1.28], Be: ['#c2ff00', 0.96],
  B: ['#ffb5b5', 0.84], C: ['#909090', 0.76], N: ['#3050f8', 0.71], O: ['#ff3b30', 0.66],
  F: ['#90e050', 0.57], Ne: ['#b3e3f5', 0.58], Na: ['#ab5cf2', 1.66], Mg: ['#8aff00', 1.41],
  Al: ['#bfa6a6', 1.21], Si: ['#f0c8a0', 1.11], P: ['#ff8000', 1.07], S: ['#ffff30', 1.05],
  Cl: ['#1ff01f', 1.02], Ar: ['#80d1e3', 1.06], K: ['#8f40d4', 2.03], Ca: ['#3dff00', 1.76],
  Sc: ['#e6e6e6', 1.7], Ti: ['#bfc2c7', 1.6], V: ['#a6a6ab', 1.53], Cr: ['#8a99c7', 1.39], Mn: ['#9c7ac7', 1.39],
  Fe: ['#e06633', 1.32], Co: ['#f090a0', 1.26], Ni: ['#50d050', 1.24], Cu: ['#c88033', 1.32],
  Zn: ['#7d80b0', 1.22], Ga: ['#c28f8f', 1.22], Ge: ['#668f8f', 1.2], As: ['#bd80e3', 1.19],
  Se: ['#ffa100', 1.2], Br: ['#a62929', 1.2], Kr: ['#5cb8d1', 1.16], Rb: ['#702eb0', 2.2], Sr: ['#00ff00', 1.95],
  Y: ['#94ffff', 1.9], Zr: ['#94e0e0', 1.75], Nb: ['#73c2c9', 1.64], Mo: ['#54b5b5', 1.54], Tc: ['#3b9e9e', 1.47],
  Ru: ['#248f8f', 1.46], Rh: ['#0a7d8c', 1.42], Pd: ['#006985', 1.39], Ag: ['#c0c0c0', 1.45], Cd: ['#ffd98f', 1.44],
  In: ['#a67573', 1.42], Sn: ['#668080', 1.39], Sb: ['#9e63b5', 1.39], Te: ['#d47a00', 1.38], I: ['#940094', 1.39],
  Xe: ['#429eb0', 1.4], Cs: ['#57178f', 2.44], Ba: ['#00c900', 2.15], Hf: ['#4dc2ff', 1.75], Ta: ['#4da6ff', 1.7],
  W: ['#2194d6', 1.62], Re: ['#267dab', 1.51], Os: ['#266696', 1.44], Ir: ['#175487', 1.41], Pt: ['#d0d0e0', 1.36],
  Au: ['#ffd123', 1.36], Hg: ['#b8b8d0', 1.32], Tl: ['#a6544d', 1.45], Pb: ['#575961', 1.46], Bi: ['#9e4fb5', 1.48],
};

const SYMBOLS = new Set(('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr ' +
  'Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu ' +
  'Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr').split(' '));

/** Element symbol of atomic number z (1 … 103). */
export const symbolOfZ = (z) => [...SYMBOLS][Math.round(z) - 1] || 'X';

/** Element symbol from a QE species label ("Fe1", "O_us", "H2") or a file name ("ni_pbe_v1.4…"). */
export function elementOf(label) {
  const t = String(label);
  const two = t.slice(0, 1).toUpperCase() + t.slice(1, 2).toLowerCase();
  if (/^[A-Za-z][a-z]/.test(t) && SYMBOLS.has(two)) return two;
  const one = t.slice(0, 1).toUpperCase();
  return SYMBOLS.has(one) ? one : t;
}

export const color = (label) => (DATA[elementOf(label)] || ['#ff66cc'])[0];
export const radius = (label) => (DATA[elementOf(label)] || [0, 1.4])[1];
