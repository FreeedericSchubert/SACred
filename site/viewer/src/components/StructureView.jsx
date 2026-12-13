// Modified for SACred (2026-12-11): per-atom colours (`atomColors`, e.g. magnetic moments), atom index on hover,
// bad metal contacts (`marks`: broken donor bonds and bonds to non-donor atoms) as labelled dashed tubes.
// Original: qe-wasm by giac97, GPL-3.0-or-later (https://github.com/giac97/qe-wasm).
import { useEffect, useRef, useState } from 'preact/hooks';
import * as THREE from 'three';
import { mergeVertices } from 'three/examples/jsm/utils/BufferGeometryUtils.js';
import { color, radius, elementOf } from '../qe/elements.js';
import { isosurface } from '../qe/isosurface.js';
import { createStage, clearGroup } from './three-setup.js';
import { Icon } from './Icon.jsx';

const BOHR = 0.529177210903;   // Å

/** Repeats per cell vector: none for molecules, and none along a vector over twice the shortest (a slab's vacuum axis). */
export function effectiveRepeat(st, n) {
  if (!st?.periodic || !st.cell) return [1, 1, 1];
  const len = st.cell.map((v) => Math.hypot(...v)), min = Math.min(...len);
  return n.map((x, i) => (len[i] > 2 * min ? 1 : x));
}

function replicate(st, n) {
  const out = [];
  const [a, b, c] = st.cell;
  const r = effectiveRepeat(st, n);
  for (let i = 0; i < r[0]; i++)
    for (let j = 0; j < r[1]; j++)
      for (let k = 0; k < r[2]; k++)
        for (const [ai, at] of st.atoms.entries())
          out.push({
            i: ai,
            s: at.s,
            c: [i, j, k],
            p: new THREE.Vector3(
              at.x + i * a[0] + j * b[0] + k * c[0],
              at.y + i * a[1] + j * b[1] + k * c[1],
              at.z + i * a[2] + j * b[2] + k * c[2]),
          });
  return out;
}

// transition metals get a tighter bond factor: their Cordero radii are large, and 1.18 x (r_M + r_C) would draw the
// pentagon diagonal M...C (2.35-2.7 A) in a graphene double vacancy as a bond (a false 6- or 8-fold planar metal)
const TM = new Set(('Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg').split(' '));
const bondMax = (s1, s2) => (TM.has(elementOf(s1)) || TM.has(elementOf(s2)) ? 1.10 : 1.18) * (radius(s1) + radius(s2));

/** Bonds [i, j, to]: to = null for a bond between two drawn atoms; for a periodic structure also half-bonds from a
 *  drawn atom i towards an image of atom j that is not drawn (across the edge of the drawn cells), to = image position. */
function bonds(atoms, st, n) {
  const out = [];
  for (let i = 0; i < atoms.length; i++)
    for (let j = i + 1; j < atoms.length; j++) {
      const d = atoms[i].p.distanceTo(atoms[j].p);
      if (d > 0.4 && d < bondMax(atoms[i].s, atoms[j].s)) out.push([i, j, null]);
    }
  if (!st?.periodic || !st.cell) return out;
  const r = effectiveRepeat(st, n), V = st.cell.map((v) => new THREE.Vector3(...v));
  const base = atoms.filter((a) => a.c.every((x) => x === 0));       // one copy of every atom, in cell 0
  const shifts = [];
  for (let x = -1; x <= 1; x++) for (let y = -1; y <= 1; y++) for (let z = -1; z <= 1; z++) shifts.push([x, y, z]);
  for (let i = 0; i < atoms.length; i++) {
    const A = atoms[i];
    for (const s of shifts) {
      const c = A.c.map((x, k) => x + s[k]);
      if (c.every((x, k) => x >= 0 && x < r[k])) continue;               // that cell is drawn: covered above
      const off = V[0].clone().multiplyScalar(c[0]).add(V[1].clone().multiplyScalar(c[1])).add(V[2].clone().multiplyScalar(c[2]));
      for (const B of base) {
        const q = B.p.clone().add(off), d = A.p.distanceTo(q);
        if (d > 0.4 && d < bondMax(A.s, B.s)) out.push([i, -1, q]);
      }
    }
  }
  return out;
}

const cssVar = (name) => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
const atomRadius = (el) => 0.42 * radius(el) + 0.12;

/** Reset view, auto-rotation and PNG export, shared by the 3D views. */
export function ViewTools({ stage, name, extra = null }) {
  const [rot, setRot] = useState(() => stage.current?.controls.autoRotate ?? true);
  useEffect(() => stage.current?.onRotate(setRot), [stage.current]);
  return (
    <div class="view-tools">
      {extra}
      <button class="icon-btn" onClick={() => stage.current?.reset()} title="Reset the view" aria-label="Reset the view"><Icon name="home" size={15} /></button>
      <button class={'icon-btn' + (rot ? ' on' : '')} onClick={() => stage.current?.setRotate(!rot)} aria-pressed={rot}
        title={rot ? 'Stop rotating' : 'Rotate'} aria-label="Rotate the view"><Icon name="rotate" size={15} /></button>
      <button class="icon-btn" onClick={() => stage.current?.snapshot(name)} title="Save the view as PNG" aria-label="Save the view as PNG"><Icon name="camera" size={15} /></button>
    </div>
  );
}

/**
 * three.js view of a structure. `density` (a cube from pp.x, optional) adds an isosurface with an isovalue slider,
 * repeated like the atoms. Hover an atom for its position; click two atoms for their distance.
 */
export function StructureView({ structure, repeat = [2, 2, 2], showCell = true, density = null, isoStart = 0.6, isoLabel = null, atomColors = null, legend = null, atomNote = null, banner = null, marks = null }) {
  const host = useRef(null);
  const stage = useRef(null);
  const parts = useRef(null);
  const [hover, setHover] = useState(null);
  const [picked, setPicked] = useState([]);   // up to two atoms, for a distance
  const [isoFrac, setIsoFrac] = useState(isoStart);
  const [, setReady] = useState(false);
  // new data starts from its own isovalue (orbitals need a lower one than valence densities)
  useEffect(() => setIsoFrac(isoStart), [density, isoStart]);
  const dmax = density ? density.data.reduce((m, x) => Math.max(m, x), 0) : 0;

  // one-time three.js setup
  useEffect(() => {
    const el = host.current;
    const s = createStage(el);
    const group = new THREE.Group();
    s.scene.add(group);
    const surface = new THREE.Group();
    const marks = new THREE.Group();   // hover halo, picked atoms, distance line
    group.add(surface, marks);
    parts.current = { group, surface, marks, framed: null, atoms: [] };
    stage.current = s;
    setReady(true);

    const ray = new THREE.Raycaster();
    const atomAt = (ev) => {
      const rect = s.renderer.domElement.getBoundingClientRect();
      const p = new THREE.Vector2(((ev.clientX - rect.left) / rect.width) * 2 - 1, -((ev.clientY - rect.top) / rect.height) * 2 + 1);
      ray.setFromCamera(p, s.camera);
      const hit = ray.intersectObjects(group.children.filter((o) => o.isInstancedMesh && o.userData.atoms), false)[0];
      return hit ? hit.object.userData.atoms[hit.instanceId] : null;
    };
    const onMove = (ev) => {
      const a = atomAt(ev);
      setHover(a ? { s: a.s, x: a.p.x, y: a.p.y, z: a.p.z, a } : null);
    };
    let down = null;
    const onDown = (ev) => { down = [ev.clientX, ev.clientY]; };
    const onUp = (ev) => {
      if (!down || Math.hypot(ev.clientX - down[0], ev.clientY - down[1]) > 4) return;   // a drag, not a click
      const a = atomAt(ev);
      setPicked((p) => (!a ? [] : p.length >= 2 || p.includes(a) ? [a] : [...p, a]));
    };
    const el2 = s.renderer.domElement;
    el2.addEventListener('pointermove', onMove);
    el2.addEventListener('pointerdown', onDown);
    el2.addEventListener('pointerup', onUp);
    el2.addEventListener('pointerleave', () => setHover(null));
    return () => {
      el2.removeEventListener('pointermove', onMove);
      el2.removeEventListener('pointerdown', onDown);
      el2.removeEventListener('pointerup', onUp);
      s.dispose();
    };
  }, []);

  // rebuild the scene whenever the structure changes
  useEffect(() => {
    const s = stage.current, P = parts.current;
    if (!s) return;
    const { group } = P;
    clearGroup(group, [P.surface, P.marks]);
    setPicked([]);
    if (!structure) { s.invalidate(); return; }

    const atoms = replicate(structure, repeat);
    P.atoms = atoms;
    const sphere = new THREE.SphereGeometry(1, 40, 28);
    const bySpecies = new Map();
    atoms.forEach((a) => { const e = elementOf(a.s); if (!bySpecies.has(e)) bySpecies.set(e, []); bySpecies.get(e).push(a); });
    const m4 = new THREE.Matrix4();
    for (const [el, list] of bySpecies) {
      const mat = new THREE.MeshPhysicalMaterial({ color: atomColors ? '#ffffff' : color(el), roughness: 0.38, metalness: 0.0, clearcoat: 0.3, clearcoatRoughness: 0.3 });
      const mesh = new THREE.InstancedMesh(sphere, mat, list.length);
      const r = atomRadius(el);
      list.forEach((a, i) => mesh.setMatrixAt(i, m4.makeScale(r, r, r).setPosition(a.p)));
      if (atomColors) { const c = new THREE.Color(); list.forEach((a, i) => mesh.setColorAt(i, c.set(atomColors[a.i] || color(el)))); }
      mesh.userData.atoms = list;
      group.add(mesh);
    }

    // bonds: two half-cylinders, each in the colour of its atom
    const bl = bonds(atoms, structure, repeat);
    if (bl.length) {
      const cyl = new THREE.CylinderGeometry(0.1, 0.1, 1, 16, 1, true);
      const mat = new THREE.MeshStandardMaterial({ roughness: 0.45, metalness: 0.05 });
      const mesh = new THREE.InstancedMesh(cyl, mat, bl.reduce((t, b) => t + (b[2] ? 1 : 2), 0));
      const up = new THREE.Vector3(0, 1, 0), col = new THREE.Color();
      let n = 0;
      for (const [i, j, img] of bl) {
        const a = atoms[i].p, b = img || atoms[j].p, mid = a.clone().add(b).multiplyScalar(0.5);
        for (const [from, to, at] of img ? [[a, mid, atoms[i]]] : [[a, mid, atoms[i]], [mid, b, atoms[j]]]) {
          const dir = to.clone().sub(from);
          m4.compose(from.clone().add(to).multiplyScalar(0.5), new THREE.Quaternion().setFromUnitVectors(up, dir.clone().normalize()), new THREE.Vector3(1, dir.length(), 1));
          mesh.setMatrixAt(n, m4);
          mesh.setColorAt(n++, col.set(color(elementOf(at.s))).lerp(new THREE.Color(cssVar('--bond') || '#9aa4b2'), 0.35));
        }
      }
      group.add(mesh);
    }

    // bad metal contacts from check_sites.classify: dashed tube metal -> nearest image of atom j, label "C30 2.33 Å"
    if (marks?.length) {
      const V = structure.periodic && structure.cell ? structure.cell.map((v) => new THREE.Vector3(...v)) : null;
      const cyl = new THREE.CylinderGeometry(0.07, 0.07, 1, 10, 1);
      const up = new THREE.Vector3(0, 1, 0);
      for (const mk of marks) {
        const col = mk.kind === 'extra' ? '#e5484d' : '#f5a524';
        const mat = new THREE.MeshBasicMaterial({ color: col, depthTest: false, transparent: true, opacity: 0.95, fog: false });
        const B0 = atoms.find((a) => a.i === mk.j && a.c.every((x) => x === 0));
        for (const A of atoms.filter((a) => a.i === mk.i)) {
          if (!B0) continue;
          let b = B0.p.clone(), best = A.p.distanceTo(b);
          if (V) for (let x = -1; x <= 1; x++) for (let y = -1; y <= 1; y++) {
            const q = B0.p.clone().addScaledVector(V[0], x).addScaledVector(V[1], y), d = A.p.distanceTo(q);
            if (d < best) { best = d; b = q; }
          }
          const dir = b.clone().sub(A.p), L = dir.length(), u = dir.clone().normalize();
          const q4 = new THREE.Quaternion().setFromUnitVectors(up, u);
          for (let t = 0.25; t < L - 0.2; t += 0.32) {      // dashes of 0.18 A, gaps of 0.14 A, clear of the atom centres
            const len = Math.min(0.18, L - 0.2 - t), m = new THREE.Mesh(cyl, mat);
            m.position.copy(A.p).addScaledVector(u, t + len / 2);
            m.quaternion.copy(q4);
            m.scale.set(1, len, 1);
            m.renderOrder = 6;
            group.add(m);
          }
          const ring = new THREE.Mesh(new THREE.SphereGeometry(1, 24, 16), new THREE.MeshBasicMaterial({ color: col, transparent: true, opacity: 0.35, depthWrite: false, fog: false }));
          ring.scale.setScalar(atomRadius(elementOf(B0.s)) * 1.45);
          ring.position.copy(b);
          group.add(ring);
          group.add(textSprite(`${elementOf(B0.s)}${mk.j + 1} ${mk.d.toFixed(2)} Å`, col, b.clone().addScaledVector(u, 1.2).add(new THREE.Vector3(0, 0, 0.6)), 4.0, 256));
        }
      }
    }

    if (showCell && structure.periodic) {
      const [a, b, cc] = structure.cell.map((v) => new THREE.Vector3(...v));
      const o = new THREE.Vector3();
      const corners = [o, a, b, cc, a.clone().add(b), a.clone().add(cc), b.clone().add(cc), a.clone().add(b).add(cc)];
      const edges = [[0, 1], [0, 2], [0, 3], [1, 4], [1, 5], [2, 4], [2, 6], [3, 5], [3, 6], [4, 7], [5, 7], [6, 7]];
      const g = new THREE.BufferGeometry().setFromPoints(edges.flatMap(([i, j]) => [corners[i], corners[j]]));
      group.add(new THREE.LineSegments(g, new THREE.LineBasicMaterial({ color: cssVar('--accent') || '#f0a050', transparent: true, opacity: 0.75, fog: false })));
      // a, b, c at the ends of the cell vectors
      [a, b, cc].forEach((v, i) => group.add(textSprite('abc'[i], cssVar('--accent-text') || '#f0a050', v.clone().multiplyScalar(1.06))));
    }

    // centre and frame (only re-frame when the system changes, not for every relaxation step)
    const box = new THREE.Box3();
    atoms.forEach((a) => box.expandByPoint(a.p));
    if (structure.periodic && effectiveRepeat(structure, repeat).some((x, i) => x !== repeat[i])) {
      // a slab: include the cell, vacuum and all, so its edges stay inside the view
      const [a, b, cc] = structure.cell.map((v) => new THREE.Vector3(...v));
      for (const p of [a, b, cc, a.clone().add(b).add(cc)]) box.expandByPoint(p);
    }
    const center = box.getCenter(new THREE.Vector3());
    group.position.copy(center).multiplyScalar(-1);
    const size = box.getSize(new THREE.Vector3()).length() + 3;
    const sig = `${structure.atoms.length}:${repeat.join('x')}:${structure.cell.flat().map((x) => x.toFixed(1)).join(',')}`;
    if (P.framed !== sig) {
      s.frame([size * 0.9, size * 0.6, size * 1.3]);
      P.framed = sig;
    }
    const dist = Math.hypot(size * 0.9, size * 0.6, size * 1.3);
    s.setFogRange(dist - 0.2 * size, dist + 1.4 * size);
    s.invalidate();
  }, [structure, repeat.join(','), showCell, atomColors, marks]);

  // hover halo, picked atoms and the distance between them
  useEffect(() => {
    const s = stage.current, P = parts.current;
    if (!s) return;
    clearGroup(P.marks);
    const halo = (a, col, opacity) => {
      const m = new THREE.Mesh(new THREE.SphereGeometry(1, 24, 16), new THREE.MeshBasicMaterial({ color: col, transparent: true, opacity, depthWrite: false, fog: false }));
      m.scale.setScalar(atomRadius(elementOf(a.s)) * 1.35);
      m.position.copy(a.p);
      P.marks.add(m);
    };
    if (hover?.a && !picked.includes(hover.a)) halo(hover.a, cssVar('--text') || '#fff', 0.18);
    picked.forEach((a) => halo(a, cssVar('--accent') || '#f0a050', 0.35));
    if (picked.length === 2) {
      const g = new THREE.BufferGeometry().setFromPoints([picked[0].p, picked[1].p]);
      const line = new THREE.Line(g, new THREE.LineDashedMaterial({ color: cssVar('--accent') || '#f0a050', dashSize: 0.15, gapSize: 0.1, depthTest: false, fog: false }));
      line.computeLineDistances();
      line.renderOrder = 5;
      P.marks.add(line);
    }
    s.invalidate();
  }, [hover?.a, picked]);

  // isosurface of the density, one copy per repeated cell
  useEffect(() => {
    const s = stage.current, P = parts.current;
    if (!s) return;
    clearGroup(P.surface);
    s.invalidate();
    if (!density || !structure) return;
    const tri = isosurface(density, isoFrac * dmax);
    if (!tri.length) return;
    for (let i = 0; i < tri.length; i++) tri[i] *= BOHR;
    // the surface spans pp.x's cell, while the atoms are drawn where the input puts them (not wrapped into a cell):
    // move every triangle by lattice vectors into the cell-sized box centred on the atoms
    // molecules: the cube's box is the cell (drawn once, not repeated)
    const cellA = structure.periodic && structure.cell ? structure.cell : density.cell.map((v) => v.map((x) => x * BOHR));
    const inv = new THREE.Matrix3().set(...[0, 1, 2].flatMap((r) => cellA.map((v) => v[r]))).invert();
    const [A, B, C] = cellA.map((v) => new THREE.Vector3(...v));
    const home = structure.atoms.reduce((v, a) => v.add(new THREE.Vector3(a.x, a.y, a.z)), new THREE.Vector3())
      .multiplyScalar(1 / structure.atoms.length).applyMatrix3(inv).subScalar(0.5);
    const cen = new THREE.Vector3(), f = new THREE.Vector3(), shift = new THREE.Vector3();
    for (let t = 0; t < tri.length; t += 9) {
      cen.set((tri[t] + tri[t + 3] + tri[t + 6]) / 3, (tri[t + 1] + tri[t + 4] + tri[t + 7]) / 3, (tri[t + 2] + tri[t + 5] + tri[t + 8]) / 3);
      f.copy(cen).applyMatrix3(inv).sub(home);
      shift.set(0, 0, 0).addScaledVector(A, Math.floor(f.x)).addScaledVector(B, Math.floor(f.y)).addScaledVector(C, Math.floor(f.z));
      for (let q = 0; q < 9; q += 3) { tri[t + q] -= shift.x; tri[t + q + 1] -= shift.y; tri[t + q + 2] -= shift.z; }
    }
    let g = new THREE.BufferGeometry();
    g.setAttribute('position', new THREE.BufferAttribute(tri, 3));
    g = mergeVertices(g, 1e-4);
    g.computeVertexNormals();
    // a large, transparent, two-sided mesh: the cheaper standard material keeps software WebGL responsive
    const mat = new THREE.MeshStandardMaterial({ color: cssVar('--cyan') || '#38bdf8', transparent: true, opacity: 0.5, roughness: 0.3,
      metalness: 0.05, side: THREE.DoubleSide, depthWrite: false });
    const r = effectiveRepeat(structure, repeat);
    const mesh = new THREE.InstancedMesh(g, mat, r[0] * r[1] * r[2]);
    const [a, b, cc] = cellA;
    const m4 = new THREE.Matrix4();
    let n = 0;
    for (let i = 0; i < r[0]; i++) for (let j = 0; j < r[1]; j++) for (let k = 0; k < r[2]; k++) {
      mesh.setMatrixAt(n++, m4.makeTranslation(i * a[0] + j * b[0] + k * cc[0], i * a[1] + j * b[1] + k * cc[1], i * a[2] + j * b[2] + k * cc[2]));
    }
    mesh.renderOrder = 1;
    P.surface.add(mesh);
    s.invalidate();
  }, [density, isoFrac, structure, repeat.join(',')]);

  const species = structure ? [...new Set(structure.atoms.map((a) => elementOf(a.s)))] : [];
  const dist = picked.length === 2 ? picked[0].p.distanceTo(picked[1].p) : null;
  return (
    <div class="structure" ref={host}>
      {!structure && <div class="structure-empty">Structure preview appears here</div>}
      {structure && <ViewTools stage={stage} name="structure.png" />}
      {legend}
      {banner && <div class="structure-banner" role="note">{banner}</div>}
      {!legend && species.length > 0 && (
        <div class="species-legend" aria-label="Elements">
          {species.map((e) => <span><i style={{ background: color(e) }} />{e}</span>)}
        </div>
      )}
      {density && (
        <label class="iso-control" title={isoLabel ? `Isosurface: all points where ${isoLabel} equals this value` : 'Isosurface: all points where the electron density equals this value'}>
          {isoLabel
            ? <>{isoLabel} = <span class="mono">{(isoFrac * dmax).toFixed(2)}</span></>
            : <>ρ = <span class="mono">{(isoFrac * dmax / BOHR ** 3).toFixed(3)}</span> e/Å³</>}
          <input type="range" min={0.1} max={0.95} step={0.05} value={isoFrac} onInput={(e) => setIsoFrac(+e.currentTarget.value)} />
        </label>
      )}
      {(hover || picked.length > 0) && (
        <div class="structure-hover">
          {dist != null
            ? <><Icon name="ruler" size={12} /> <b>{elementOf(picked[0].s)}–{elementOf(picked[1].s)}</b> {dist.toFixed(3)} Å</>
            : hover ? <><b>{hover.s}{hover.a.i + 1}</b>{atomNote ? ` ${atomNote(hover.a.i)}` : ''} · {hover.x.toFixed(3)} {hover.y.toFixed(3)} {hover.z.toFixed(3)} Å{picked.length === 1 ? ' · click another atom' : ' · click two atoms to measure'}</>
              : <>click another atom for the distance</>}
        </div>
      )}
    </div>
  );
}

/** A text label that always faces the camera. */
export function textSprite(text, col, position, scale = 0.5, width = 128) {
  const c = document.createElement('canvas');
  c.width = width; c.height = 64;
  const g = c.getContext('2d');
  g.font = '600 40px Inter Variable, ui-sans-serif, system-ui, sans-serif';
  g.textAlign = 'center'; g.textBaseline = 'middle';
  g.fillStyle = col;
  g.fillText(text, width / 2, 34);
  const tex = new THREE.CanvasTexture(c);
  tex.colorSpace = THREE.SRGBColorSpace;
  const s = new THREE.Sprite(new THREE.SpriteMaterial({ map: tex, depthTest: false, transparent: true, fog: false }));
  s.scale.set(scale, scale * 64 / width, 1);
  s.renderOrder = 10;
  s.position.copy(position);
  return s;
}
