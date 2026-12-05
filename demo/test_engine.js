const AFE = require('./engine.js');
const fs = require('fs'), zlib = require('zlib');
const T = __dirname + '/../assets/test_data/';
const rd = (p) => zlib.gunzipSync(fs.readFileSync(T + p)).toString();
(async () => {
  const names = ['BLANK01', 'BLANK02', 'MOCK01', 'SAMPLE_A', 'SAMPLE_B', 'SAMPLE_C'];
  const types = { BLANK01: 'negative', BLANK02: 'negative', MOCK01: 'positive' };
  const samples = names.map((n) => ({ name: n, type: types[n] || 'sample',
    r1: AFE.parseFastq(rd(`reads/illumina/${n}_R1.fastq.gz`)), r2: AFE.parseFastq(rd(`reads/illumina/${n}_R2.fastq.gz`)) }));
  const opts = { platform: 'illumina', primerF: 'CCTACGGGAGGCAGCAG', primerR: 'GACTACAGGGTATCTAATCC', primerMismatch: 2,
                 maxEE: 2, minLen: 50, maxLen: 0, minSize: 8, alpha: 2, lrMaxEERate: 0.01 };
  const t0 = Date.now();
  const res = await AFE.run({ samples, reference: rd('db/mock_16s_train.fa.gz') }, opts, () => {});
  console.log('time ms', Date.now() - t0);
  console.log('track', names.map((n, i) => n + ' ' + JSON.stringify(res.track[i])).join('\n'));
  console.log('ASVs', res.asvs.length, 'chimeras', res.chimeras, 'contaminants', res.contaminants, 'depth', res.depth);
  for (const a of res.asvs) console.log(a.id, a.seq.length, a.counts.join(','), a.lin.filter(x => x).slice(-2).join(' | '), a.identity.toFixed(3), a.contaminant ? 'CONTAM' : '');
  console.log('alpha', JSON.stringify(res.alpha));
  console.log('beta explained', res.beta && res.beta.explained.map(x => x.toFixed(2)));
})();
