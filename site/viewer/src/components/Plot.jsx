import { useEffect, useRef } from 'preact/hooks';
import uPlot from 'uplot';
import 'uplot/dist/uPlot.min.css';
import { Icon } from './Icon.jsx';

const css = (n) => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
// canvas fonts cannot use var(): resolve the families once per chart
const mono = () => css('--mono') || 'ui-monospace, monospace';
const sans = () => css('--sans') || 'system-ui, sans-serif';

/** Numbers in tooltips and CSV: 4 significant digits, exponents for very large or small values. */
export const num = (v) => (v == null || Number.isNaN(v) ? '' : v !== 0 && (Math.abs(v) >= 1e5 || Math.abs(v) < 1e-3) ? v.toExponential(3) : String(+v.toPrecision(5)));

/** Floating readout at the cursor: x, then every visible labelled series with a value there. */
function tooltip() {
  let tip;
  const esc = (t) => String(t).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
  return {
    hooks: {
      init: (u) => { tip = document.createElement('div'); tip.className = 'u-tip'; u.over.appendChild(tip); },
      setCursor: (u) => {
        const { left, top, idx } = u.cursor;
        if (idx == null || left == null || left < 0) { tip.style.display = 'none'; return; }
        const rows = [];
        u.series.forEach((sr, i) => {
          if (i === 0 || !sr.show || !sr.label || sr.tooltip === false) return;
          const v = u.data[i][idx];
          if (v == null) return;
          const c = typeof sr.stroke === 'function' ? sr.stroke(u, i) : sr.stroke;
          rows.push(`<span class="u-tip-s"><i style="background:${esc(c || 'currentColor')}"></i>${esc(sr.label)}</span><b>${esc(num(v))}</b>`);
        });
        if (!rows.length) { tip.style.display = 'none'; return; }
        const xl = u.axes[0]?.label || u.series[0]?.label;
        tip.innerHTML = `<div class="u-tip-x">${esc(xl ? xl.replace(/\s*\(.*\)$/, '') : 'x')} = <b>${esc(num(u.data[0][idx]))}</b></div><div class="u-tip-rows">${rows.join('')}</div>`;
        tip.style.display = 'block';
        const W = u.over.clientWidth, H = u.over.clientHeight, w = tip.offsetWidth, h = tip.offsetHeight;
        const minLeft = 4 - u.over.offsetLeft;   // may extend over the y axis, never past the chart
        tip.style.left = `${left + 14 + w > W ? Math.max(left - 14 - w, minLeft) : left + 14}px`;
        tip.style.top = `${Math.min(Math.max(top - h / 2, 0), H - h)}px`;
      },
    },
  };
}

/** Axis styling shared by every chart. */
export function axis(label, extra = {}) {
  return {
    label,
    stroke: css('--muted'),
    grid: { stroke: css('--grid'), width: 1 },
    ticks: { stroke: css('--grid'), width: 1 },
    font: `11px ${mono()}`,
    labelFont: `600 11px ${sans()}`,
    ...extra,
  };
}

/** Tick labels for log-scaled axes: 1e-3 style. */
export const logValues = (u, vals) => vals.map((v) => (v == null ? '' : v >= 0.01 && v < 1000 ? String(+v.toPrecision(2)) : v.toExponential(0).replace('e', 'e')));

/** Decade ticks for a log axis, every second decade when there are many (small charts). */
export const logSplits = (u, i, min, max) => {
  const lo = Math.floor(Math.log10(min)), hi = Math.ceil(Math.log10(max)), step = hi - lo > 5 ? 2 : 1;
  const out = [];
  for (let e = hi; e >= lo; e -= step) out.unshift(10 ** e);
  return out.filter((v) => v >= min * 0.999 && v <= max * 1.001);
};

export const palette = () => [css('--accent'), css('--cyan'), css('--violet'), css('--green'), css('--pink')];

/**
 * Thin uPlot wrapper. `options(width)` builds the uPlot options, `data` is the
 * aligned data table. The chart is rebuilt when `rebuildKey` changes and
 * updated in place (setData) otherwise.
 * `onFrame({top, height, min, max})` reports, after every draw, where the plotting area sits
 * (CSS px relative to the component) and the y-range shown, so a sibling panel can align with it.
 */
export function Plot({ options, data, rebuildKey = '', height = 240, empty, onFrame, name = 'chart' }) {
  const host = useRef(null);
  const plot = useRef(null);
  const optsRef = useRef(options);
  optsRef.current = options;
  const frameRef = useRef(onFrame);
  frameRef.current = onFrame;
  const last = useRef('');

  const hasData = data && data[0] && data[0].length > 0;

  useEffect(() => {
    if (!hasData) return;
    const el = host.current;
    const build = () => {
      plot.current?.destroy();
      const opts = optsRef.current(el.clientWidth);
      const report = (u) => {
        if (!frameRef.current) return;
        const o = u.over.getBoundingClientRect(), h = el.parentNode.getBoundingClientRect();
        const f = { top: o.top - h.top, height: o.height, min: u.scales.y.min, max: u.scales.y.max };
        const key = JSON.stringify(f);
        if (key !== last.current) { last.current = key; frameRef.current(f); }
      };
      opts.hooks = { ...opts.hooks, draw: [...(opts.hooks?.draw || []), report] };
      // shared look: labels-only legend, a readout at the cursor, the nearest series highlighted (few series only)
      const few = (opts.series?.length || 0) <= 9;
      opts.legend = { live: false, ...opts.legend };
      opts.cursor = { ...(few ? { focus: { prox: 24 } } : {}), points: { size: 7, width: 2 }, ...opts.cursor };
      if (few) opts.focus = { alpha: 0.3, ...opts.focus };
      if (few && opts.tooltip !== false) opts.plugins = [...(opts.plugins || []), tooltip()];
      plot.current = new uPlot({ ...opts, width: el.clientWidth, height }, data, el);
    };
    build();
    const ro = new ResizeObserver(() => plot.current?.setSize({ width: el.clientWidth, height }));
    ro.observe(el);
    return () => { ro.disconnect(); plot.current?.destroy(); plot.current = null; };
  }, [rebuildKey, hasData, height]);

  useEffect(() => {
    if (plot.current && hasData) plot.current.setData(data);
  }, [data]);

  // export: the chart as PNG (on the panel colour) and its data table as CSV
  const png = () => {
    const u = plot.current;
    if (!u) return;
    const src = u.ctx.canvas, out = document.createElement('canvas');
    out.width = src.width; out.height = src.height;
    const g = out.getContext('2d');
    g.fillStyle = css('--panel') || '#fff';
    g.fillRect(0, 0, out.width, out.height);
    g.drawImage(src, 0, 0);
    out.toBlob((b) => save(b, `${name}.png`), 'image/png');
  };
  const csv = () => {
    const u = plot.current;
    if (!u) return;
    const q = (t) => (/[",\n]/.test(t) ? `"${t.replace(/"/g, '""')}"` : t);
    const cols = u.series.map((sr, i) => (i === 0 ? u.axes[0]?.label || 'x' : sr.label || `series ${i}`));
    const rows = u.data[0].map((_, r) => u.data.map((col) => num(col[r])).join(','));
    save(new Blob([[cols.map(q).join(','), ...rows].join('\n') + '\n'], { type: 'text/csv' }), `${name}.csv`);
  };
  return (
    <div class="plot" style={{ minHeight: height }}>
      {!hasData && <div class="plot-empty">{empty || 'Run the calculation to see data here'}</div>}
      {hasData && (
        <div class="plot-tools">
          <button class="icon-btn" onClick={png} title="Save the chart as PNG" aria-label="Save the chart as PNG"><Icon name="image" size={14} /></button>
          <button class="icon-btn" onClick={csv} title="Download the data as CSV" aria-label="Download the data as CSV"><Icon name="table" size={14} /></button>
        </div>
      )}
      <div ref={host} />
    </div>
  );
}

function save(blob, filename) {
  const a = Object.assign(document.createElement('a'), { href: URL.createObjectURL(blob), download: filename });
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}
