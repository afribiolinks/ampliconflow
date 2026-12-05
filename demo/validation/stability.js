// Stability test between versions: runs the bundled example data through the app and compares family and
// genus shares with the stored baseline (stability_baseline.json). Any taxon holding >= 1% of a sample whose
// share moves by more than 0.5 percentage points is reported, and the script exits with code 1.
//
//   node stability.js <page url> [--update]        (needs Playwright with Chromium, and python3 for unzipping)
//
// Run it before every release; after an intended change, review the differences and run with --update.
const { chromium } = require('playwright');
const fs = require('fs'), path = require('path'), os = require('os'), { execFileSync } = require('child_process');
const BASE = path.join(__dirname, 'stability_baseline.json');
const RUNS = [
  { key: '16S Illumina, classify (Kaiju-style)', marker: '16s', pf: 'illumina', check: ['#mode-classify', '#clf-kaiju'] },
  { key: '16S Illumina, classify (Kraken-style)', marker: '16s', pf: 'illumina', check: ['#mode-classify', '#clf-kraken'] },
  { key: '16S Illumina, sequence variants (naive Bayes)', marker: '16s', pf: 'illumina', check: ['#mode-variants', '#vtax-nb'], variants: true },
  { key: '16S PacBio, classify (Kaiju-style)', marker: '16s', pf: 'pacbio', check: ['#mode-classify', '#clf-kaiju'] },
  { key: '16S Nanopore, classify (Kaiju-style)', marker: '16s', pf: 'ont', check: ['#mode-classify', '#clf-kaiju'] },
  { key: 'ITS Illumina, classify (Kaiju-style)', marker: 'its', pf: 'illumina', check: ['#mode-classify', '#clf-kaiju'] },
];
const csv = (t) => t.trim().split('\n').filter((l) => !l.startsWith('#')).map((l) => { const out = []; let cur = '', q = false; for (const ch of l) { if (ch === '"') q = !q; else if (ch === ',' && !q) { out.push(cur); cur = ''; } else cur += ch; } out.push(cur); return out; });
function shares(dir, variants) {
  const res = {};
  if (variants) {
    const rows = csv(fs.readFileSync(path.join(dir, 'variant_table.csv'), 'utf8')), h = rows[0], fi = h.indexOf('family'), gi = h.indexOf('genus'), si = h.indexOf('total') + 1;
    for (const [rank, ci] of [['family', fi], ['genus', gi]]) {
      for (let s = si; s < h.length; s++) {
        const tot = rows.slice(1).reduce((a, r) => a + Number(r[s]), 0), m = {};
        for (const r of rows.slice(1)) { const k = r[ci] || '(not assigned)'; m[k] = (m[k] || 0) + Number(r[s]); }
        for (const [k, v] of Object.entries(m)) (res[h[s]] = res[h[s]] || {})[rank + ':' + k] = tot ? 100 * v / tot : 0;
      }
    }
    return res;
  }
  for (const rank of ['family', 'genus']) for (const r of csv(fs.readFileSync(path.join(dir, 'tables', 'taxa_' + rank + '.csv'), 'utf8')).slice(1)) (res[r[0]] = res[r[0]] || {})[rank + ':' + r[4]] = Number(r[1]);
  return res;
}
(async () => {
  const url = process.argv[2], update = process.argv.includes('--update');
  if (!url) { console.error('usage: node stability.js <page url> [--update]'); process.exit(2); }
  const b = await chromium.launch(), ctx = await b.newContext({ acceptDownloads: true }), p = await ctx.newPage(), out = {};
  await p.goto(url); await p.waitForFunction(() => document.querySelectorAll('#sample-table tbody tr').length === 6, null, { timeout: 60000 });
  for (const R of RUNS) {
    await p.click('text=Start over with new files').catch(() => {});
    await p.check('#mk-' + R.marker); await p.check('#pf-' + R.pf); await p.waitForTimeout(400); await p.click('#btn-example');
    await p.waitForFunction((m) => document.querySelectorAll('#sample-table tbody tr').length === 6 && document.querySelector('#example-note').textContent.includes(m === 'its' ? 'ITS' : '16S'), R.marker, { timeout: 120000 }); await p.waitForTimeout(500);
    for (const id of R.check) await p.check(id);
    await p.click('#btn-run');
    await Promise.race([p.waitForSelector('#report .tiles', { timeout: 600000 }), p.waitForFunction(() => !document.querySelector('#run-error').hidden, null, { timeout: 600000 })]);
    if (await p.isVisible('#run-error')) throw new Error(R.key + ': ' + (await p.textContent('#run-error')));
    const [dl] = await Promise.all([p.waitForEvent('download', { timeout: 300000 }), p.click('text=Download all figures and tables (.zip)')]);
    const tmp = fs.mkdtempSync(path.join(os.tmpdir(), 'afstab-')), zip = path.join(tmp, 'r.zip'); await dl.saveAs(zip);
    execFileSync('python3', ['-m', 'zipfile', '-e', zip, tmp]);
    out[R.key] = shares(tmp, R.variants); fs.rmSync(tmp, { recursive: true, force: true });
    console.log('ran', R.key);
  }
  await b.close();
  const version = (fs.readFileSync(path.join(__dirname, '..', 'local', 'app.py'), 'utf8').match(/__version__ = "([^"]+)"/) || [])[1];
  if (update || !fs.existsSync(BASE)) { fs.writeFileSync(BASE, JSON.stringify({ version, runs: out }, null, 0)); console.log('baseline written for version', version); return; }
  const base = JSON.parse(fs.readFileSync(BASE, 'utf8')), flags = [];
  for (const [k, samples] of Object.entries(base.runs)) for (const [s, tx] of Object.entries(samples)) {
    const now = (out[k] || {})[s] || {};
    for (const t of new Set([...Object.keys(tx), ...Object.keys(now)])) { const a = tx[t] || 0, c = now[t] || 0; if (Math.max(a, c) >= 1 && Math.abs(a - c) > 0.5) flags.push(k + ' | ' + s + ' | ' + t + ': ' + a.toFixed(2) + '% -> ' + c.toFixed(2) + '%'); }
  }
  console.log('compared with baseline of version', base.version, '->', version);
  if (flags.length) { console.log(flags.length + ' shares moved by more than 0.5 percentage points:\n  ' + flags.join('\n  ')); process.exit(1); }
  console.log('stable: no family or genus share (>= 1%) moved by more than 0.5 percentage points');
})().catch((e) => { console.error('FAILED', e.message); process.exit(2); });
