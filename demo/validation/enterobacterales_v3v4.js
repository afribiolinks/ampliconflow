const K = require(require('path').join(__dirname, '..', 'kaiju16s', 'kaiju16s.js')), A = require(process.argv[3]), fs = require('fs');
const F = 'CCTACGGGNGGCWGCAG', Rv = 'GACTACHVGGGTATCTAATCC';
K.loadDB(async (n) => fs.readFileSync(process.argv[2] + n, 'utf8')).then(({ db, manifest }) => {
  const m = db.meta, amp = (s) => { const a = A.findPrimer(s, F, 2, 400); if (a < 0) return null; const rc = A.revcomp(s); const b = A.findPrimer(rc, Rv, 2, 700); if (b < 0) return null; const e = s.length - b; return e > a + 300 ? s.slice(a, e - 0) : null; };
  const C = new K.Classifier(db, manifest.cutoffs ? { rankMinId: manifest.cutoffs } : {});
  const NB = new K.NaiveBayes(db, { minBoot: 80 });
  const fam = {}, out = { kaiju: {}, nb: {} };
  const tally = (k, true_f, L) => { const o = out[k][true_f] = out[k][true_f] || { family_ok: 0, order_only: 0, other_family: 0, higher: 0, n: 0 }; o.n++;
    if (!L) { o.higher++; return; } if (L[4] === true_f) o.family_ok++; else if (L[4]) o.other_family++; else if (L[3] === 'Enterobacterales') o.order_only++; else o.higher++; };
  let n = 0;
  for (let r = 0; r < m.acc.length; r++) {
    const L = m.lineages[m.lin[r]]; if (L[3] !== 'Enterobacterales') continue;
    const s = amp(db.seq(r)); if (!s) continue; n++;
    // leave the reference itself in (species present) — what V3-V4 can resolve at best
    tally('kaiju', L[4], C.classify(s).lineage); tally('nb', L[4], NB.classify(s).lineage);
  }
  console.log('Enterobacterales references with a V3-V4 amplicon:', n);
  for (const k of ['kaiju', 'nb']) { console.log('==', k); for (const [f, o] of Object.entries(out[k]).sort((a, b) => b[1].n - a[1].n)) console.log('  ' + f.padEnd(22), JSON.stringify(o)); }
});
