// run the app on a folder of FASTQ files with a sample sheet, save the results ZIP
const { chromium } = require('playwright'); const fs = require('fs'); const path = require('path');
(async () => {
  const [url, dir, sheet, out, conf] = process.argv.slice(2); const C = JSON.parse(conf);
  const b = await chromium.launch(); const ctx = await b.newContext({ viewport: { width: 1200, height: 900 }, acceptDownloads: true });
  await ctx.route(/cdnjs\.cloudflare\.com\/ajax\/libs\/jszip/, (r) => r.fulfill({ path: process.env.JSZIP, contentType: 'text/javascript' }));
  const p = await ctx.newPage(); const errs = []; p.on('pageerror', (e) => errs.push(e.message));
  await p.goto(url); await p.waitForFunction(() => document.querySelectorAll('#sample-table tbody tr').length === 6, null, { timeout: 30000 });
  await p.check('#pf-' + (C.pf || 'illumina')); await p.waitForTimeout(300);
  const files = fs.readdirSync(dir).filter((f) => /\.(fastq|fq|bam)(\.gz)?$/.test(f)).map((f) => path.join(dir, f));
  await p.setInputFiles('#file-input', files);
  await p.waitForFunction((n) => document.querySelectorAll('#sample-table tbody tr').length === n, C.n, { timeout: 60000 });
  if (sheet !== '-') { await p.setInputFiles('#sheet-input', sheet); await p.waitForTimeout(500); }
  for (const id of C.check || []) await p.check(id);
  for (const id of C.uncheck || []) await p.uncheck(id);
  for (const [id, v] of Object.entries(C.fill || {})) await p.fill(id, String(v));
  const t0 = Date.now(); await p.click('#btn-run');
  await Promise.race([p.waitForSelector('#report .tiles', { timeout: 3600000 }), p.waitForFunction(() => !document.querySelector('#run-error').hidden, null, { timeout: 3600000 })]);
  if (await p.isVisible('#run-error')) { console.log('ERROR', await p.textContent('#run-error')); process.exit(1); }
  console.log('time', ((Date.now() - t0) / 1000).toFixed(1), 's', JSON.stringify(await p.$$eval('.tile', (t) => t.map((x) => x.textContent))));
  const [dl] = await Promise.all([p.waitForEvent('download', { timeout: 600000 }), p.click('text=Download all figures and tables (.zip)')]);
  await dl.saveAs(out); console.log('saved', out, 'errors', errs); await b.close();
})().catch((e) => { console.error('FAILED', e.message); process.exit(1); });
