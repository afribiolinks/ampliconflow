// Screen GTDB 16S genes for contamination: classify each against the NCBI RefSeq 16S (type strain) index.
//   node gtdb_screen.js <ncbi-index-dir>/ <gtdb_ssu.fna.gz> <gtdb_ssu_lineages.tsv> <out screen.tsv>
// Then: python3 screen_gtdb.py <gtdb_ssu_lineages.tsv> <screen.tsv> <contaminant_ssu.tsv>
// classify every GTDB 16S against the NCBI RefSeq 16S index (type strains); record identity and NCBI lineage
const K = require(require('path').join(__dirname, 'kaiju16s.js')), fs = require('fs'), zlib = require('zlib');
const { Worker, isMainThread, parentPort, workerData } = require('worker_threads');
if (isMainThread) {
  const [dbdir, fa, tsv, out] = process.argv.slice(2), T = 4;
  const seqs = zlib.gunzipSync(fs.readFileSync(fa)).toString().split('>').slice(1).map((b) => { const i = b.indexOf('\n'); return [b.slice(0, i).trim(), b.slice(i + 1).replace(/\n/g, '')]; });
  const parts = []; for (let w = 0; w < T; w++) parts.push(new Promise((res) => { const wk = new Worker(__filename, { workerData: { dbdir, seqs: seqs.filter((_, i) => i % T === w) } }); wk.on('message', res); }));
  Promise.all(parts).then((r) => { fs.writeFileSync(out, r.flat().map((x) => x.join('\t')).join('\n') + '\n'); console.log('screened', r.flat().length); });
} else {
  K.loadDB(async (n) => fs.readFileSync(workerData.dbdir + n, 'utf8')).then(({ db, manifest }) => {
    const C = new K.Classifier(db, { rankMinId: manifest.cutoffs || K.RANK_MIN_ID }), out = [];
    for (const [id, s] of workerData.seqs) { const o = C.classify(s); out.push([id, (o.identity || 0).toFixed(4), ((o.lineage || []).slice(0, 6)).join(';')]); }
    parentPort.postMessage(out);
  });
}
