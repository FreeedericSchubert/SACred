// Chemistry Europe (Wiley) view percentile
//
// Ranks an article's "Full text views/downloads" (Wiley's Article Metrics box) against
// the articles its journal published online in the same year, e.g. "top 10 %".
//
// Wiley serves article pages behind a Cloudflare JavaScript check, so scripts outside a
// browser get HTTP 403. This file therefore runs in your own browser: open any page on
// https://chemistry-europe.onlinelibrary.wiley.com, paste this file into the DevTools
// console (F12 → Console), then call
//
//   await viewPercentile()                            // the article on the open page
//   await viewPercentile('10.1002/chem.202400001')    // any article of a journal on this site
//   await viewPercentile(doi, {sample: 400, months: 6})
//
// Options
//   sample  reference articles to fetch (default 200; 'all' for every article of the period)
//   delay   ms between two Wiley page requests (default 2000; robots.txt asks for >= 1000)
//   months  compare with articles published online within ± months of this one instead of
//           the calendar year. Wiley's count is cumulative since publication, so a paper
//           from December has had less time than the January papers it is ranked against.
//   mailto  your e-mail for Crossref's polite pool (optional)
//
// The list of articles comes from Crossref (covers, frontispieces and corrigenda removed);
// a random but fixed sample of it is fetched from Wiley. View counts are cached in
// localStorage for 7 days, so a second DOI from the same journal and year reuses the
// sample, and a run that is interrupted continues where it stopped.

(() => {
  const CACHE_DAYS = 7;
  const NON_RESEARCH = /^((front|back|inside( front| back)?) cover|cover (feature|picture|profile)|frontispiece|corrigendum|correction|erratum|retraction|expression of concern|issue information|masthead|graphical abstract)\b/i;
  // some covers carry the plain article title in Crossref; Wiley's article type gives them away
  const NON_RESEARCH_TYPE = /cover|frontispiece|corrigend|correction|erratum|retraction|issue information/i;
  const BUCKETS = [1, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100];

  const sleep = ms => new Promise(r => setTimeout(r, ms));
  const ymd = d => d.toISOString().slice(0, 10);
  const fmt = x => (x < 10 ? x.toFixed(1) : Math.round(x).toString());

  function normDoi(s) {
    return s.trim().replace(/^(https?:\/\/(dx\.)?doi\.org\/|doi:\s*)/i, '').toLowerCase();
  }

  function pageDoi() {
    const meta = document.querySelector('meta[name="citation_doi"]');
    if (meta) return meta.content;
    const m = location.pathname.match(/\/doi\/(?:abs\/|full\/|epdf\/)?(10\.\d+\/[^?#]+)/);
    return m ? decodeURIComponent(m[1]) : '';
  }

  async function crossref(path, params, mailto) {
    const url = new URL('https://api.crossref.org' + path);
    for (const [k, v] of Object.entries(params || {})) url.searchParams.set(k, v);
    if (mailto) url.searchParams.set('mailto', mailto);
    const r = await fetch(url);
    if (!r.ok) throw new Error(`Crossref answered HTTP ${r.status} for ${url}`);
    return (await r.json()).message;
  }

  function onlineDate(work) {
    const p = (work['published-online'] || work.published || work['published-print'])['date-parts'][0];
    return new Date(Date.UTC(p[0], (p[1] || 1) - 1, p[2] || 1));
  }

  async function listJournal(issn, from, until, mailto) {
    const items = [];
    for (let cursor = '*'; ;) {
      const msg = await crossref(`/journals/${issn}/works`, {
        filter: `from-online-pub-date:${from},until-online-pub-date:${until},type:journal-article`,
        select: 'DOI,title',
        rows: 1000,
        cursor,
      }, mailto);
      items.push(...msg.items);
      if (msg.items.length < 1000) return items;
      cursor = msg['next-cursor'];
    }
  }

  // Fisher-Yates on a seeded generator (FNV-1a hash → mulberry32): the same journal and
  // period always give the same sample, so the cache is reused across target DOIs.
  function seededSample(arr, n, seedText) {
    let a = 2166136261;
    for (const c of seedText) a = Math.imul(a ^ c.charCodeAt(0), 16777619);
    const rand = () => {
      a = (a + 0x6d2b79f5) >>> 0;
      let t = Math.imul(a ^ (a >>> 15), a | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
    const out = arr.slice();
    const k = Math.min(n, out.length);
    for (let i = 0; i < k; i++) {
      const j = i + Math.floor(rand() * (out.length - i));
      [out[i], out[j]] = [out[j], out[i]];
    }
    return out.slice(0, k);
  }

  function cached(doi) {
    try {
      const e = JSON.parse(localStorage.getItem('wvp:' + doi));
      if (e && Date.now() - e.at < CACHE_DAYS * 864e5) return e;
    } catch {}
    return null;
  }

  function store(doi, e) {
    try { localStorage.setItem('wvp:' + doi, JSON.stringify(e)); } catch {}
  }

  async function fetchPage(doi) {
    let r;
    try {
      r = await fetch('/doi/' + encodeURI(doi), {headers: {Accept: 'text/html,application/xhtml+xml'}});
    } catch {
      // a redirect to another Wiley host fails the same-origin fetch
      throw new Error(`Could not load ${doi} from ${location.host}; open a page on the site that hosts its journal and run it there.`);
    }
    if (!r.ok) throw Object.assign(new Error(`Wiley answered HTTP ${r.status} for ${doi}`), {status: r.status});
    const doc = new DOMParser().parseFromString(await r.text(), 'text/html');
    const digits = (doc.querySelector('.number-of-downloads span')?.textContent || '').replace(/\D/g, '');
    return {
      views: digits ? Number(digits) : null,
      type: doc.querySelector('.primary-heading')?.textContent.trim() || null,
      at: Date.now(),
    };
  }

  function wilson(k, n, z = 1.96) {
    const p = k / n, d = 1 + z * z / n;
    const c = (p + z * z / (2 * n)) / d;
    const h = z * Math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d;
    return [Math.max(0, c - h), Math.min(1, c + h)];
  }

  // Mid-rank of the target among the reference articles plus itself, as "top x %".
  // The interval is the 95 % Wilson interval for the share of the period's articles
  // with more views, i.e. how far a census of the whole period could move the result.
  function rank(v, vals) {
    const n = vals.length;
    const above = vals.filter(x => x > v).length;
    const ties = vals.filter(x => x === v).length;
    const top = 100 * (above + (ties + 1) / 2) / (n + 1);
    const [lo, hi] = wilson(above + ties / 2, n);
    return {n, place: above + 1, top, lo: 100 * lo, hi: 100 * hi, bucket: BUCKETS.find(b => top <= b)};
  }

  async function viewPercentile(doi, {sample = 200, delay = 2000, months = null, mailto = null} = {}) {
    doi = normDoi(doi || pageDoi());
    if (!doi) throw new Error('No DOI given and none found on this page.');
    delay = Math.max(delay, 1000);

    const work = await crossref('/works/' + doi, null, mailto);
    const issn = (work['issn-type'] || []).find(i => i.type === 'electronic')?.value || work.ISSN?.[0];
    if (!issn) throw new Error(`Crossref lists no ISSN for ${doi}`);
    const journal = work['container-title']?.[0] || issn;
    const online = onlineDate(work);
    let from, until;
    if (months) {
      from = new Date(online);
      from.setUTCMonth(from.getUTCMonth() - months);
      until = new Date(online);
      until.setUTCMonth(until.getUTCMonth() + months);
    } else {
      from = new Date(Date.UTC(online.getUTCFullYear(), 0, 1));
      until = new Date(Date.UTC(online.getUTCFullYear(), 11, 31));
    }

    console.log(`${journal}: listing articles published online ${ymd(from)} to ${ymd(until)} (Crossref) …`);
    const all = (await listJournal(issn, ymd(from), ymd(until), mailto))
      .filter(w => !NON_RESEARCH.test((w.title?.[0] || '').trim()))
      .map(w => w.DOI.toLowerCase())
      .sort();
    const n = sample === 'all' ? all.length : sample;
    const refDois = seededSample(all, n + 1, `${issn} ${ymd(from)} ${ymd(until)}`)
      .filter(d => d !== doi)
      .slice(0, n);
    const todo = refDois.filter(d => !cached(d));
    console.log(`${all.length} articles; sample of ${refDois.length}: ${refDois.length - todo.length} cached, ` +
                `${todo.length} to fetch (about ${Math.ceil(todo.length * (delay + 1500) / 60000)} min).`);

    const target = await fetchPage(doi);
    if (target.views == null) throw new Error(`No "Full text views/downloads" on the page of ${doi}.`);
    store(doi, target);

    let stopped = null;
    for (let i = 0; i < todo.length; i++) {
      await sleep(delay);
      try {
        store(todo[i], await fetchPage(todo[i]));
      } catch (e) {
        if (e.status === 404) { store(todo[i], {views: null, type: null, at: Date.now()}); continue; }
        stopped = `${e.message} after ${i} of ${todo.length} pages; run again later to continue.`;
        console.warn(stopped);
        break;
      }
      if ((i + 1) % 20 === 0) console.log(`  ${i + 1} / ${todo.length}`);
    }

    const ref = refDois.map(cached).filter(e => e && e.views != null && !NON_RESEARCH_TYPE.test(e.type || ''));
    if (ref.length < 20) throw new Error(`Only ${ref.length} reference articles with a view count; too few to rank.`);
    const vals = ref.map(e => e.views).sort((a, b) => a - b);
    const q = p => vals[Math.round(p * (vals.length - 1))];
    const same = target.type ? ref.filter(e => e.type === target.type).map(e => e.views) : [];

    const result = {
      doi,
      title: (work.title?.[0] || '').replace(/<[^>]+>/g, ''),
      journal,
      publishedOnline: ymd(online),
      type: target.type,
      views: target.views,
      period: [ymd(from), ymd(until)],
      articlesInPeriod: all.length,
      referenceViews: {n: vals.length, median: q(0.5), p75: q(0.75), p90: q(0.9), p99: q(0.99)},
      all: rank(target.views, vals),
      sameType: same.length >= 30 ? rank(target.views, same) : null,
      incomplete: stopped,
    };

    // with every article of the period fetched there is no sampling error to report
    const census = refDois.length === all.filter(d => d !== doi).length;
    const say = (label, r) =>
      `  ${label}: place ${r.place} of ${r.n + 1}, top ${fmt(r.top)} %` +
      `${census ? '' : `  (95 % CI ${fmt(r.lo)}–${fmt(r.hi)} %)`}  →  top ${r.bucket} %`;
    console.log([
      `${result.journal}, ${result.type || 'article'} published online ${result.publishedOnline}`,
      `"${result.title}"`,
      `Full text views/downloads: ${result.views}`,
      `Ranked against ${vals.length} of ${all.length} articles published online ${result.period.join(' to ')}:`,
      say('all article types', result.all),
      result.sameType ? say(`${result.type} only`, result.sameType)
        : result.type ? `  (fewer than 30 "${result.type}" articles in the sample for a same-type rank)` : '',
      `  reference views: median ${q(0.5)}, 75th pct ${q(0.75)}, 90th pct ${q(0.9)}, 99th pct ${q(0.99)}`,
      until > new Date() ? '  note: the period is not over yet, later articles are missing from it.' : '',
      stopped ? `  incomplete: ${stopped}` : '',
    ].filter(Boolean).join('\n'));
    return result;
  }

  window.viewPercentile = viewPercentile;
  console.log("viewPercentile(doi?, {sample, delay, months, mailto}) is ready; e.g. await viewPercentile()");
})();
