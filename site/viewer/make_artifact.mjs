// dist/index.html → artifact.html: the claude.ai artifact publisher wraps the page in its own <html>/<head>/<body>,
// so keep only the title, theme script, stylesheet and module script from <head> and the body content.
import { readFileSync, writeFileSync } from 'node:fs';
const html = readFileSync(new URL('./dist/index.html', import.meta.url), 'utf8');
const head = html.match(/<head>([\s\S]*)<\/head>/)[1]
  .replace(/<meta charset[^>]*>\s*/i, '').replace(/<meta name="viewport"[^>]*>\s*/i, '');
const body = html.match(/<body>([\s\S]*)<\/body>/)[1];
writeFileSync(new URL('./artifact.html', import.meta.url), `${head.trim()}\n${body.trim()}\n`);
console.log('artifact.html written');
