import { render } from 'preact';
import { App } from './App.jsx';
import './vendor.css';
import './styles.css';

render(<App />, document.getElementById('app'));

// sliders draw their track filled up to the value (vendor.css: --fill)
const fill = (el) => {
  const min = +el.min || 0, max = el.max === '' ? 100 : +el.max;
  el.style.setProperty('--fill', `${(100 * (+el.value - min)) / (max - min || 1)}%`);
};
document.addEventListener('input', (e) => { if (e.target.type === 'range') fill(e.target); }, true);
let queued = 0;
new MutationObserver(() => {
  if (queued) return;
  queued = requestAnimationFrame(() => { queued = 0; document.querySelectorAll('input[type=range]').forEach(fill); });
}).observe(document.getElementById('app'), { subtree: true, childList: true, attributes: true, attributeFilter: ['value', 'max'] });
