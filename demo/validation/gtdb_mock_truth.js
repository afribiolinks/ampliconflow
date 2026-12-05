// GTDB genus of each mock strain: its full-length expected 16S sequence(s) classified against the GTDB index
const K = require(require('path').join(__dirname, '..', 'kaiju16s', 'kaiju16s.js')), fs = require('fs');
const [dbdir, M] = process.argv.slice(2), out = {};
K.loadDB(async (n) => fs.readFileSync(dbdir + n, 'utf8')).then(({ db, manifest }) => {
  const C = new K.Classifier(db, { rankMinId: manifest.cutoffs || K.RANK_MIN_ID });
  for (const d of ['mock-16', 'mock-18', 'mock-22']) {
    const recs = fs.readFileSync(M + '/repo/data/' + d + '/source/expected-sequences.fasta', 'utf8').split('>').slice(1).map((b) => { const [h, ...l] = b.split('\n'); return [h.trim(), l.join('').toUpperCase().replace(/U/g, 'T')]; });
    out[d] = {};
    for (const [h, s] of recs) { const o = C.classify(s); const key = h.replace(/_/g, ' ').split(' ').slice(0, 2).join(' '); (out[d][key] = out[d][key] || []).push({ genus: (o.lineage || [])[5] || '', family: (o.lineage || [])[4] || '', id: o.identity }); }
  }
  fs.writeFileSync(M + '/truth_gtdb.json', JSON.stringify(out, null, 1));
  for (const d in out) console.log(d, Object.entries(out[d]).map(([k, v]) => k.split(' ')[0] + '→' + [...new Set(v.map((x) => x.genus || '?'))].join('/')).join(', '));
});
