// SACred viewer: relaxed sites with metal d PDOS, S3 escape paths, S1 vibrational modes, and drag-and-drop of pw.x / cube / PDOS files.
// Data: public/data/ (written by export.py from the project's pw.x outputs). Viewer components: qe-wasm (GPL-3.0-or-later).
import { useEffect, useMemo, useRef, useState } from 'preact/hooks';
import { StructureView } from './components/StructureView.jsx';
import { Plot, axis, palette, num } from './components/Plot.jsx';
import { Icon } from './components/Icon.jsx';
import { newRun, feed, RY_EV, BOHR_ANG } from './qe/parse.js';
import { structuresFromRun } from './qe/structure.js';
import { readCube } from './qe/cube.js';
import { symbolOfZ } from './qe/elements.js';

const css = (n) => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const cache = new Map();
const getJSON = (path) => {
  if (!cache.has(path)) cache.set(path, fetch(path, { cache: 'no-cache' }).then((r) => { if (!r.ok) throw new Error(`${path}: ${r.status}`); return r.json(); }));
  return cache.get(path);
};
const useJSON = (path) => {
  const [d, setD] = useState(null), [err, setErr] = useState(null);
  useEffect(() => { setD(null); setErr(null); if (path) getJSON(path).then(setD, (e) => setErr(String(e))); }, [path]);
  return [d, err];
};

/** Flat exported arrays → StructureView format (Å). */
const toStructure = (symbols, cellFlat, pos) => ({
  cell: [cellFlat.slice(0, 3), cellFlat.slice(3, 6), cellFlat.slice(6, 9)],
  atoms: symbols.map((s, i) => ({ s, x: pos[3 * i], y: pos[3 * i + 1], z: pos[3 * i + 2] })),
  periodic: true,
});
const dist = (p, i, j) => Math.hypot(p[3 * i] - p[3 * j], p[3 * i + 1] - p[3 * j + 1], p[3 * i + 2] - p[3 * j + 2]);
const NONMETAL = new Set(['H', 'B', 'C', 'N', 'O', 'S', 'P']);

/** Diverging colour for a magnetic moment: −max blue … 0 grey … +max red. */
function momentColors(mag, max) {
  const lerp = (a, b, t) => a.map((x, i) => Math.round(x + (b[i] - x) * t));
  const neg = [59, 130, 246], mid = [170, 175, 185], pos = [239, 68, 68];
  return mag.map((m) => { const t = Math.max(-1, Math.min(1, m / max)); const c = t < 0 ? lerp(mid, neg, -t) : lerp(mid, pos, t); return `rgb(${c.join(',')})`; });
}
const MomentLegend = ({ max }) => (
  <div class="legend-bar">μ <span class="mono">−{max.toFixed(1)}</span>
    <i style={{ background: 'linear-gradient(90deg, rgb(59,130,246), rgb(170,175,185), rgb(239,68,68))' }} />
    <span class="mono">+{max.toFixed(1)}</span> μB</div>
);

/** Small line chart with an optional marker on one x and optional horizontal reference lines. */
function LinePlot({ x, ys, labels, xlabel, ylabel, mark = null, refs = [], height = 200, name, points = true }) {
  const cols = palette();
  const data = useMemo(() => {
    const d = [x, ...ys, ...refs.map((r) => x.map(() => r.y))];
    if (mark != null) d.push(x.map((v, i) => (i === mark ? ys[0][i] : null)));
    return d;
  }, [x, ys, refs, mark]);
  const options = () => ({
    scales: { x: { time: false } },
    axes: [axis(xlabel), axis(ylabel)],
    series: [{ label: xlabel },
      ...ys.map((_, i) => ({ label: labels[i], stroke: cols[i % cols.length], width: 2, spanGaps: false, points: { show: points, size: 6 } })),
      ...refs.map((r) => ({ label: r.label, stroke: css('--faint'), width: 1, dash: [5, 4], points: { show: false } })),
      ...(mark != null ? [{ label: '', stroke: css('--text'), width: 0, tooltip: false, points: { show: true, size: 11, fill: css('--accent'), stroke: css('--text') } }] : [])],
  });
  return <Plot options={options} data={data} rebuildKey={`${labels.join()}|${refs.length}|${mark != null}|${x.length}`} height={height} name={name} />;
}

// ------------------------------------------------------------------------------------------------ PDOS
// data/pdos/<dir>.json (export.py): projwfc.x PDOS per spin vs E − E_F; spin down drawn below zero.
function PdosPanel({ dir, states }) {
  const [p, err] = useJSON(`data/pdos/${dir}.json`);
  const [k, setK] = useState('bare');
  const st = p?.states[k] || p?.states.bare;
  const cols = palette();
  const parts = st ? [['d_up', 'd_dn', `${st.metal} d`, cols[0]], ['p_up', 'p_dn', `donor p (${st.donors.join(', ')})`, cols[1]],
    ...(st.h_up ? [['h_up', 'h_dn', 'H s', cols[2]]] : [])] : [];
  const data = useMemo(() => (st ? [st.E, ...parts.flatMap(([u, d]) => [st[u], st[d].map((v) => -v)])] : null), [st]);
  const options = () => ({
    scales: { x: { time: false } },
    axes: [axis('E − E_F (eV)'), axis('PDOS (states/eV), ↑ up / ↓ down', { values: (u, v) => v.map((x) => num(Math.abs(x))) })],
    series: [{ label: 'E − E_F (eV)' }, ...parts.flatMap(([, , l, c]) => [
      { label: `${l} ↑`, stroke: c, width: 1.5, points: { show: false } },
      { label: `${l} ↓`, stroke: c, width: 1.5, dash: [4, 3], points: { show: false } }])],
    hooks: { draw: [(u) => {                       // E_F and zero line
      const c = u.ctx, x = u.valToPos(0, 'x', true), y = u.valToPos(0, 'y', true);
      c.save(); c.strokeStyle = css('--faint'); c.lineWidth = 1; c.setLineDash([3, 3]);
      c.beginPath(); c.moveTo(x, u.bbox.top); c.lineTo(x, u.bbox.top + u.bbox.height); c.stroke();
      c.setLineDash([]); c.beginPath(); c.moveTo(u.bbox.left, y); c.lineTo(u.bbox.left + u.bbox.width, y); c.stroke(); c.restore();
    }] },
  });
  const label = { bare: 'bare', H_M: `H on ${st?.metal ?? 'M'}` };
  return (
    <div class="panel">
      <h2>Projected DOS</h2>
      {err && <p class="note bad">{err}</p>}
      {st && (
        <>
          <div class="controls">
            {states.length > 1 && <div class="segmented">{states.map((s) => <button class={s === k ? 'on' : ''} onClick={() => setK(s)}>{label[s] || s}</button>)}</div>}
            <span class="mono">ε_d {num(st.eps_d)} eV</span><span class="mono">m_d {st.m_d.toFixed(2)} μB</span>
          </div>
          <Plot options={options} data={data} rebuildKey={`${dir}|${k}|${parts.length}`} height={300} name={`${dir}_${k}_pdos`} />
          <p class="note">Löwdin-projected DOS from projwfc.x, spin up above and spin down below zero (dashed); donor p summed over the {st.donors.length > 1 ? 'donor atoms' : 'donors'}. ε_d: d-band centre over −10…5 eV; m_d: |n↑ − n↓| of the occupied d states (−15…0 eV), as dft/dband_test.py. Source <code>{st.src}</code>, E_F {st.E_F.toFixed(3)} eV{st.src.includes('pdos_k4') ? ' (nscf 4×4×1, as Fig. S1)' : ' (3×3×1 SCF of the bare site)'}.</p>
        </>
      )}
    </div>
  );
}

// ------------------------------------------------------------------------------------------------ sites
const WARN = { left: 'metal left the site', partial: 'metal partly detached from its donors', extra: 'metal bonded to a non-donor atom' };

function Sites({ index }) {
  const [q, setQ] = useState(''), [metal, setMetal] = useState('all'), [sort, setSort] = useState('dG'), [onlyPdos, setOnlyPdos] = useState(false);
  const [sel, setSel] = useState(() => (index.sites.find((s) => s.dir === 'Co-N3C_DV') || index.sites[0]).dir);
  const metals = useMemo(() => ['all', ...[...new Set(index.sites.map((s) => s.metal))].sort()], [index]);
  const rows = useMemo(() => {
    const t = q.trim().toLowerCase();
    const r = index.sites.filter((s) => (metal === 'all' || s.metal === metal) && (!onlyPdos || s.pdos) && (!t || s.motif.toLowerCase().includes(t)));
    const key = (s) => (s.dG_H == null ? 99 : s.dG_H);           // signed: most negative (strongest H binding) first
    return r.sort((a, b) => (sort === 'dG' ? key(a) - key(b) : a.motif.localeCompare(b.motif)));
  }, [index, q, metal, sort, onlyPdos]);
  const meta = index.sites.find((s) => s.dir === sel);
  const [site, err] = useJSON(`data/sites/${sel}.json`);
  const states = site ? Object.keys(site.states) : [];
  const [state, setState] = useState('bare');
  const st = site?.states[states.includes(state) ? state : states.includes('bare') ? 'bare' : states[0]];
  const [frame, setFrame] = useState(-1);
  const [colorMag, setColorMag] = useState(false);
  useEffect(() => setFrame(-1), [sel, state]);

  const frames = st ? (st.frames?.length ? st.frames : [st.pos]) : [];
  const fi = frame < 0 || frame >= frames.length ? frames.length - 1 : frame;
  const pos = frames[fi];
  const structure = useMemo(() => (st && pos ? toStructure(st.symbols, st.cell, pos) : null), [st, pos]);
  const mi = st ? st.symbols.findIndex((s) => !NONMETAL.has(s)) : -1;
  const magMax = st?.mag_atoms ? Math.max(0.3, ...st.mag_atoms.map(Math.abs)) : 1;
  const colors = useMemo(() => (colorMag && st?.mag_atoms ? momentColors(st.mag_atoms, magMax) : null), [colorMag, st, magMax]);
  const donors = useMemo(() => {
    if (!st || mi < 0) return [];
    return st.symbols.map((s, j) => ({ s, j, d: dist(st.pos, mi, j) })).filter((a) => a.j !== mi && a.d < 2.4).sort((a, b) => a.d - b.d).slice(0, 6);
  }, [st, mi]);
  const eRel = st?.frame_E?.length ? st.frame_E.map((e) => e - st.frame_E[st.frame_E.length - 1]) : null;

  return (
    <div class="page">
      <aside class="panel side">
        <h2>Sites <span class="count">{rows.length} of {index.sites.length}</span></h2>
        <input type="search" placeholder="Search motif, e.g. N3C" value={q} onInput={(e) => setQ(e.currentTarget.value)} />
        <div class="controls">
          <select value={metal} onChange={(e) => setMetal(e.currentTarget.value)} aria-label="Metal">{metals.map((m) => <option value={m}>{m === 'all' ? 'all metals' : m}</option>)}</select>
          <select value={sort} onChange={(e) => setSort(e.currentTarget.value)} aria-label="Sort"><option value="dG">sort by ΔG_H (− → +)</option><option value="name">sort by name</option></select>
          <button class={`btn ${onlyPdos ? 'on' : ''}`} onClick={() => setOnlyPdos(!onlyPdos)} title="only sites with a projected DOS">with PDOS ({index.sites.filter((s) => s.pdos).length})</button>
        </div>
        <div class="list">
          {rows.map((s) => (
            <button class={`row ${s.dir === sel ? 'on' : ''}`} onClick={() => setSel(s.dir)} title={s.stability ? 'pyrolysis stability studied' : ''}>
              {s.stability && <span class="dot" />}
              <span class="name">{s.motif}{(s.note || s.note_dG) && <span class="warn" title={WARN[s.note || s.note_dG]}> ⚠</span>}</span>
              <span class="val">{s.dG_H == null ? '–' : `${s.dG_H >= 0 ? '+' : ''}${s.dG_H.toFixed(2)}`}</span>
            </button>
          ))}
        </div>
        <p class="note">ΔG_H in eV (PBE-D3, +0.24 eV correction as in data/dgh_graphene.csv). <span class="dot" /> pyrolysis-stability sites. <span class="warn">⚠</span> metal left the site, partly detached or bonded to a non-donor atom (bare or ΔG_H state; materials/graphene/check_sites.py).</p>
      </aside>
      <section class="main">
        {err && <div class="panel bad">{err}</div>}
        <div class="view-row">
          <div class="panel" style={{ padding: 8 }}>
            <StructureView structure={structure} repeat={[1, 1, 1]} atomColors={colors}
              legend={colors ? <MomentLegend max={magMax} /> : null}
              atomNote={st?.mag_atoms ? (i) => `μ ${st.mag_atoms[i] >= 0 ? '+' : ''}${st.mag_atoms[i].toFixed(2)} μB` : null}
              marks={st?.note?.marks || null}
              banner={st?.note ? <>⚠ {st.note.text}{st.note.marks?.length > 0 && <span class="banner-key">{st.note.marks.some((m) => m.kind === 'extra') && <span><i class="k-extra" />bond to a non-donor</span>}{st.note.marks.some((m) => m.kind === 'lost') && <span><i class="k-lost" />broken donor bond</span>}</span>}</> : null} />
          </div>
          <div class="panel">
            <h3>{meta?.motif}</h3>
            <div class="segmented" style={{ margin: '10px 0' }}>
              {states.map((k) => <button class={site.states[k] === st ? 'on' : ''} onClick={() => setState(k)}>{k}</button>)}
            </div>
            {st && (
              <dl class="kv">
                <dt>atoms</dt><dd>{st.symbols.length}</dd>
                <dt>E</dt><dd>{st.E?.toFixed(3)} eV</dd>
                <dt>total moment</dt><dd>{st.mag == null ? '–' : st.mag.toFixed(2)} μB</dd>
                {mi >= 0 && st.mag_atoms && <><dt>{st.symbols[mi]} moment</dt><dd>{st.mag_atoms[mi].toFixed(2)} μB</dd></>}
                {meta?.dG_H != null && <><dt>ΔG_H ({meta.dG_state})</dt><dd>{meta.dG_H.toFixed(3)} eV</dd></>}
                {meta?.E_f != null && <><dt>E_f</dt><dd>{meta.E_f.toFixed(3)} eV</dd></>}
                {donors.map((a) => <><dt>{st.symbols[mi]}–{a.s}{a.j + 1}</dt><dd>{a.d.toFixed(3)} Å</dd></>)}
              </dl>
            )}
            <div class="controls" style={{ marginTop: 12 }}>
              <button class={`btn ${colorMag ? 'on' : ''}`} onClick={() => setColorMag(!colorMag)} disabled={!st?.mag_atoms}>Colour by moment</button>
            </div>
            {st?.note && <p class="note warn">⚠ {st.note.text}</p>}
            <p class="note">Hover an atom for its moment; click two atoms for their distance.</p>
          </div>
        </div>
        {frames.length > 1 && (
          <div class="panel">
            <h2>Relaxation</h2>
            <div class="controls">
              step <input type="range" min={0} max={frames.length - 1} step={1} value={fi} onInput={(e) => setFrame(+e.currentTarget.value)} />
              <span class="mono">{fi + 1} / {frames.length}</span>
              {eRel && <span class="mono">E − E_final = {num(eRel[fi])} eV</span>}
            </div>
            {eRel && <LinePlot x={eRel.map((_, i) => i + 1)} ys={[eRel]} labels={['E − E_final (eV)']} xlabel="step" ylabel="E − E_final (eV)" mark={fi} height={180} name={`${sel}_${state}_relax`} />}
            <p class="note">Up to 40 steps per relaxation are kept, evenly spaced; the last one is the final geometry.</p>
          </div>
        )}
        {meta?.pdos ? <PdosPanel dir={sel} states={meta.pdos} key={sel} /> : <div class="panel"><h2>Projected DOS</h2><p class="note">No PDOS for this site yet: projwfc.x was run only for sites with a valid ΔG_H on the metal, and some of those are still running or not pulled.</p></div>}
      </section>
    </div>
  );
}

// ------------------------------------------------------------------------------------------------ S3 paths
function Paths({ index }) {
  const [sel, setSel] = useState(index.paths[0]?.dir);
  const [p, err] = useJSON(sel ? `data/paths/${sel}.json` : null);
  const [i, setI] = useState(0), [play, setPlay] = useState(false);
  useEffect(() => { setI(0); setPlay(false); }, [sel]);
  useEffect(() => {
    if (!play || !p) return;
    const t = setInterval(() => setI((k) => (k + 1) % p.frames.length), 700);
    return () => clearInterval(t);
  }, [play, p]);
  const f = p?.frames[Math.min(i, p.frames.length - 1)];
  const structure = useMemo(() => (p && f ? toStructure(p.symbols, p.cell, f.pos) : null), [p, f]);
  const x = p ? p.frames.map((g) => g.s) : [], y = p ? p.frames.map((g) => g.dE) : [];
  const peak = p ? Math.max(...y.filter((v) => v != null)) : null;
  return (
    <div class="page wide">
      <section class="main">
        <div class="panel">
          <div class="controls">
            {index.paths.map((q) => <button class={`btn ${q.dir === sel ? 'on' : ''}`} onClick={() => setSel(q.dir)}>{q.motif}</button>)}
            <span class="count">S3: IDPP path from the Co site (s = 0) to Co as an adatom on a C6 hollow next to the emptied site (s = 1); PBE-D3 energy per image. Not a NEB.</span>
          </div>
        </div>
        {err && <div class="panel bad">{err}</div>}
        {p && (
          <div class="view-row">
            <div class="panel" style={{ padding: 8 }}><StructureView structure={structure} repeat={[1, 1, 1]} /></div>
            <div class="panel">
              <h3>{p.motif}</h3>
              <dl class="kv" style={{ marginTop: 10 }}>
                <dt>image</dt><dd>{f.image}</dd>
                <dt>s</dt><dd>{f.s.toFixed(3)}</dd>
                <dt>ΔE</dt><dd>{f.dE == null ? '–' : `${f.dE.toFixed(3)} eV`}</dd>
                <dt>moment</dt><dd>{f.mag == null ? '–' : `${f.mag.toFixed(2)} μB`}</dd>
                <dt>highest ΔE</dt><dd>{peak?.toFixed(2)} eV</dd>
                <dt>end state</dt><dd>{p.frames.at(-1).dE?.toFixed(2)} eV</dd>
              </dl>
              {!f.converged && <p class="note warn">SCF not converged for this image: geometry only, no energy.</p>}
              <p class="note">run: <code>{f.run}</code></p>
              <p class="note">Escape within the pyrolysis time needs ΔE below the gate (4.68 eV for 1 h at 1000 °C, 5.03 eV for 5 h at 1050 °C). The end state alone is above both.</p>
            </div>
          </div>
        )}
        {p && (
          <div class="panel">
            <div class="controls">
              <button class="icon-btn" onClick={() => setPlay(!play)} title={play ? 'Pause' : 'Play'}><Icon name={play ? 'pause' : 'play'} /></button>
              image <input type="range" min={0} max={p.frames.length - 1} step={1} value={i} onInput={(e) => { setPlay(false); setI(+e.currentTarget.value); }} />
              <span class="mono">{i + 1} / {p.frames.length}</span>
            </div>
            <LinePlot x={x} ys={[y]} labels={['ΔE (eV)']} xlabel="path coordinate s" ylabel="ΔE (eV)" mark={y[i] == null ? null : i}
              refs={[{ y: 4.68, label: 'gate 1 h, 1000 °C' }, { y: 5.03, label: 'gate 5 h, 1050 °C' }]} height={220} name={`${sel}_s3`} />
          </div>
        )}
      </section>
    </div>
  );
}

// ------------------------------------------------------------------------------------------------ S1 modes
function Modes({ index }) {
  const [sel, setSel] = useState(index.modes[0]?.dir);
  const [m, err] = useJSON(sel ? `data/modes/${sel}.json` : null);
  const [k, setK] = useState(0), [amp, setAmp] = useState(0.3), [t, setT] = useState(0), [run, setRun] = useState(true);
  useEffect(() => setK(0), [sel]);
  useEffect(() => {
    if (!run) return;
    let id, last = 0;
    const step = (now) => { if (now - last > 45) { last = now; setT(now / 1000); } id = requestAnimationFrame(step); };
    id = requestAnimationFrame(step);
    return () => cancelAnimationFrame(id);
  }, [run]);
  const mode = m?.modes[k];
  const structure = useMemo(() => {
    if (!m || !mode) return null;
    const pos = m.pos.slice(), s = amp * Math.sin(2 * Math.PI * 0.8 * t);
    m.idx.forEach((a, j) => { for (let c = 0; c < 3; c++) pos[3 * a + c] += s * mode.vec[3 * j + c]; });
    return toStructure(m.symbols, m.cell, pos);
  }, [m, mode, amp, t]);
  const colors = useMemo(() => {
    if (!m) return null;
    // free atoms in element colours, the fixed rest of the sheet grey
    return m.symbols.map((_, i) => (m.idx.includes(i) ? null : 'rgb(150,155,165)'));
  }, [m]);
  return (
    <div class="page wide">
      <section class="main">
        <div class="panel">
          <div class="controls">
            {index.modes.map((q) => <button class={`btn ${q.dir === sel ? 'on' : ''}`} onClick={() => setSel(q.dir)}>{q.system}{q.n_imag ? ` · ${q.n_imag} imag.` : ''}</button>)}
          </div>
        </div>
        {err && <div class="panel bad">{err}</div>}
        {m && (
          <div class="view-row">
            <div class="panel" style={{ padding: 8 }}><StructureView structure={structure} repeat={[1, 1, 1]} atomColors={colors} /></div>
            <div class="panel">
              <h3>{m.system}</h3>
              <p class="note">Partial Hessian over {m.idx.length} atoms (finite differences, PBE-D3); the rest of the sheet is greyed out and fixed.</p>
              <h2 style={{ marginTop: 12 }}>Modes (cm⁻¹)</h2>
              <div class="modes">
                {m.modes.map((q, j) => <button class={`${j === k ? 'on' : ''} ${q.nu_cm1 < 0 ? 'imag' : ''}`} onClick={() => setK(j)}>{q.nu_cm1 < 0 ? `${Math.abs(q.nu_cm1).toFixed(0)}i` : q.nu_cm1.toFixed(0)}</button>)}
              </div>
              <div class="controls" style={{ marginTop: 12 }}>
                <button class="icon-btn" onClick={() => setRun(!run)} title={run ? 'Pause' : 'Play'}><Icon name={run ? 'pause' : 'play'} /></button>
                amplitude <input type="range" min={0.05} max={0.6} step={0.05} value={amp} onInput={(e) => setAmp(+e.currentTarget.value)} />
                <span class="mono">{amp.toFixed(2)} Å</span>
              </div>
              <p class="note">Displacements are scaled so the largest atom moves by the amplitude; imaginary modes in red.</p>
            </div>
          </div>
        )}
      </section>
    </div>
  );
}

// ------------------------------------------------------------------------------------------------ open files
/** Columns of a projwfc.x PDOS file (pdos_tot, pdos_atm#…): header "# E (eV) ldos(E) pdos(E) …". */
function readPdos(text) {
  const lines = text.split('\n');
  const head = lines.find((l) => l.startsWith('#'));
  const names = head ? head.replace(/^#\s*/, '').replace(/E\s*\(eV\)/, 'E').split(/\s+/).filter(Boolean) : [];
  const rows = lines.filter((l) => l.trim() && !l.startsWith('#')).map((l) => l.trim().split(/\s+/).map(Number));
  if (!rows.length || rows[0].length < 2 || rows.some((r) => r.some(Number.isNaN))) throw new Error('not a PDOS table');
  const cols = rows[0].map((_, c) => rows.map((r) => r[c]));
  return { x: cols[0], ys: cols.slice(1), labels: cols.slice(1).map((_, c) => names[c + 1] || `col ${c + 2}`) };
}

function parsePw(text) {
  const r = newRun();
  for (const line of text.split('\n')) feed(r, line);
  const frames = structuresFromRun(r, true);
  const E = r.scf.map((c) => c.energy * RY_EV);
  return { frames, E, final: r.finalEnergy ?? r.energy, mag: r.magnetization, errors: r.errors };
}

function cubeStructure(c) {
  const cell = c.cell.map((v) => v.map((x) => x * BOHR_ANG));
  return { cell, atoms: c.atoms.map((a) => ({ s: symbolOfZ(a.Z), x: a.pos[0] * BOHR_ANG, y: a.pos[1] * BOHR_ANG, z: a.pos[2] * BOHR_ANG })), periodic: true };
}

function OpenFile() {
  const [items, setItems] = useState([]), [cur, setCur] = useState(0), [over, setOver] = useState(false), [msg, setMsg] = useState('');
  const [fi, setFi] = useState(-1);
  const input = useRef(null);
  const load = async (files) => {
    const out = [], bad = [];
    for (const f of files) {
      const text = await f.text();
      try {
        if (/\.cube$/i.test(f.name)) { const c = readCube(text); out.push({ name: f.name, kind: 'cube', cube: c, structure: cubeStructure(c) }); }
        else if (/pdos|\.dos$/i.test(f.name) || /^#\s*E\s*\(eV\)/.test(text)) out.push({ name: f.name, kind: 'pdos', ...readPdos(text) });
        else { const r = parsePw(text); if (!r.frames.length) throw new Error('no structure found'); out.push({ name: f.name, kind: 'pw', ...r }); }
      } catch (e) { bad.push(`${f.name}: ${e.message}`); }
    }
    setMsg(bad.join(' · '));
    if (out.length) { setItems((it) => [...it, ...out]); setCur(items.length); setFi(-1); }
  };
  const it = items[cur];
  const frames = it?.kind === 'pw' ? it.frames : [];
  const k = fi < 0 || fi >= frames.length ? frames.length - 1 : fi;
  return (
    <div class="page wide">
      <section class="main">
        <div class={`panel drop ${over ? 'over' : ''}`} onDragOver={(e) => { e.preventDefault(); setOver(true); }} onDragLeave={() => setOver(false)}
          onDrop={(e) => { e.preventDefault(); setOver(false); load([...e.dataTransfer.files]); }} onClick={() => input.current.click()}>
          <input ref={input} type="file" multiple onChange={(e) => load([...e.currentTarget.files])} />
          <b>Drop files here</b> or click to choose. Files stay in your browser.
          <p class="note">pw.x output (<code>.out</code>: structure, relaxation, energies) · pp.x <code>.cube</code> (density isosurface, e.g. spin density with plot_num = 6) · projwfc.x <code>pdos_tot</code> / <code>pdos_atm#…</code> (DOS plot)</p>
        </div>
        {msg && <div class="panel bad">{msg}</div>}
        {items.length > 0 && <div class="files">{items.map((x, j) => <button class={`btn ${j === cur ? 'on' : ''}`} onClick={() => { setCur(j); setFi(-1); }}>{x.name}</button>)}</div>}
        {it?.kind === 'cube' && <div class="panel" style={{ padding: 8 }}><div class="view-row" style={{ gridTemplateColumns: '1fr' }}><StructureView structure={it.structure} repeat={[1, 1, 1]} density={it.cube} /></div></div>}
        {it?.kind === 'pw' && (
          <>
            <div class="view-row">
              <div class="panel" style={{ padding: 8 }}><StructureView structure={frames[k]} repeat={[1, 1, 1]} /></div>
              <div class="panel">
                <h3>{it.name}</h3>
                <dl class="kv" style={{ marginTop: 10 }}>
                  <dt>atoms</dt><dd>{frames[k].atoms.length}</dd>
                  <dt>geometries</dt><dd>{frames.length}</dd>
                  <dt>SCF cycles</dt><dd>{it.E.length}</dd>
                  {it.final != null && <><dt>final E</dt><dd>{(it.final * RY_EV).toFixed(4)} eV</dd></>}
                  {it.mag != null && <><dt>total moment</dt><dd>{it.mag.toFixed(2)} μB</dd></>}
                </dl>
                {it.errors?.length > 0 && <p class="note bad">{it.errors.join(' · ')}</p>}
              </div>
            </div>
            {frames.length > 1 && (
              <div class="panel">
                <div class="controls">step <input type="range" min={0} max={frames.length - 1} value={k} onInput={(e) => setFi(+e.currentTarget.value)} /><span class="mono">{k + 1} / {frames.length}</span></div>
                {it.E.length > 1 && <LinePlot x={it.E.map((_, j) => j + 1)} ys={[it.E.map((e) => e - it.E.at(-1))]} labels={['E − E_last (eV)']} xlabel="SCF cycle" ylabel="E − E_last (eV)" height={180} name="relax" mark={it.E.length === frames.length ? k : null} />}
              </div>
            )}
          </>
        )}
        {it?.kind === 'pdos' && (
          <div class="panel">
            <h3>{it.name}</h3>
            <LinePlot x={it.x} ys={it.ys} labels={it.labels} xlabel="E (eV)" ylabel="states / eV" height={320} name={it.name} points={false} />
          </div>
        )}
        {!items.length && <div class="empty">Drop your own outputs here. The metal d PDOS of the sites with a projwfc.x run is in the Sites tab.</div>}
      </section>
    </div>
  );
}

// ------------------------------------------------------------------------------------------------ shell
const TABS = [['sites', 'Sites'], ['paths', 'S3 escape paths'], ['modes', 'S1 modes'], ['open', 'Open files']];

const HOST_THEME = document.documentElement.dataset.theme && document.documentElement.dataset.hostTheme;   // set by index.html

function useTheme() {
  const [pref, setPref] = useState(() => { try { return localStorage.getItem('sacred.theme') || 'auto'; } catch { return 'auto'; } });
  useEffect(() => {
    const light = pref === 'light' || (pref === 'auto' && (HOST_THEME ? HOST_THEME === 'light' : window.matchMedia?.('(prefers-color-scheme: light)').matches));
    document.documentElement.dataset.theme = light ? 'light' : 'dark';
    try { localStorage.setItem('sacred.theme', pref); } catch { /* private mode */ }
  }, [pref]);
  const next = { auto: 'light', light: 'dark', dark: 'auto' };
  return [pref, () => setPref(next[pref])];
}

export function App() {
  const [tab, setTab] = useState(() => (TABS.some(([k]) => `#${k}` === location.hash) ? location.hash.slice(1) : 'sites'));
  const [index, err] = useJSON('data/index.json');
  const [theme, cycle] = useTheme();
  useEffect(() => { history.replaceState(null, '', `#${tab}`); }, [tab]);
  useEffect(() => { const on = () => { const k = location.hash.slice(1); if (TABS.some(([t]) => t === k)) setTab(k); }; addEventListener('hashchange', on); return () => removeEventListener('hashchange', on); }, []);
  return (
    <div class="shell" key={theme}>
      <header class="top">
        <h1>SACred viewer<small>graphene single-atom sites · Quantum ESPRESSO, PBE-D3</small></h1>
        <span class="spacer" />
        <nav class="tabs">{TABS.map(([k, l]) => <button class={tab === k ? 'on' : ''} onClick={() => setTab(k)}>{l}</button>)}</nav>
        <button class="icon-btn" onClick={cycle} title={`Theme: ${theme}`}><Icon name={theme === 'auto' ? 'auto' : theme === 'light' ? 'sun' : 'moon'} /></button>
      </header>
      <div class="top-line" />
      {err && tab !== 'open' && <div class="empty bad">Could not load data/index.json ({err}).</div>}
      {!index && !err && tab !== 'open' && <div class="empty">Loading…</div>}
      {index && tab === 'sites' && <Sites index={index} />}
      {index && tab === 'paths' && <Paths index={index} />}
      {index && tab === 'modes' && <Modes index={index} />}
      {tab === 'open' && <OpenFile />}
      <footer class="foot">
        Data: {index?.source || 'SACred pw.x outputs'}. Viewer components from <a href="https://github.com/giac97/qe-wasm" target="_blank" rel="noopener">qe-wasm</a> (giac97), GPL-3.0-or-later; this viewer is GPL-3.0-or-later too; its full source ships with the page as source maps (assets/*.js.map).
      </footer>
    </div>
  );
}
