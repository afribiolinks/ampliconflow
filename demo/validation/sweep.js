const A = require(process.argv[2]), fs = require('fs'), dir = process.argv[3];
const parse = (f) => { const L = fs.readFileSync(f, 'utf8').split('\n'), out = []; for (let i = 0; i + 3 < L.length; i += 4) out.push({ seq: L[i + 1].trim(), qual: L[i + 3].trim() }); return out; };
const names = fs.readdirSync(dir).filter((f) => f.endsWith('_R1_001.fastq')).sort();
const samples = names.map((f) => ({ name: f.split('_')[0], type: f.startsWith('Mock') ? 'positive' : 'sample', r1: parse(dir + '/' + f), r2: parse(dir + '/' + f.replace('_R1_', '_R2_')) }));
const dada = new Set(fs.readFileSync(process.argv[4], 'utf8').split('\n').filter((l) => l && l[0] !== '>'));
const mock = fs.readFileSync(dir + '/HMP_MOCK.v35.fasta', 'utf8').split('>').slice(1).map((b) => b.split('\n').slice(1).join('').toUpperCase());
const mi = samples.findIndex((s) => s.name === 'Mock');
(async () => {
  const tc = A.chooseTruncation(samples, 2, 20);
  for (const [alpha, minSize] of JSON.parse(process.argv[5])) {
    const opts = { platform: 'illumina', primerF: '', primerR: '', primerMismatch: 2, maxEE: 2, minLen: 50, maxLen: 0, minSize, alpha, lrMaxEERate: 0.01, clusterId: 0.97, trunc1: tc.trunc1, trunc2: tc.trunc2 };
    const R = await A.run({ samples, reference: null }, opts);
    for (const a of R.asvs) a.counts = a.counts.map((c) => (c < 2 ? 0 : c));
    const asvs = R.asvs.filter((a) => a.counts.some((c) => c > 0));
    const tot = asvs.reduce((s, a) => s + a.counts.reduce((x, y) => x + y, 0), 0);
    const shared = asvs.filter((a) => dada.has(a.seq));
    const inMock = asvs.filter((a) => a.counts[mi] > 0), exact = inMock.filter((a) => mock.some((m) => m.includes(a.seq)));
    console.log(JSON.stringify({ alpha, minSize, asvs: asvs.length, shared: shared.length, readsShared: +(shared.reduce((s, a) => s + a.counts.reduce((x, y) => x + y, 0), 0) / tot).toFixed(4), mock: inMock.length, mockExact: exact.length, chim: R.chimeras }));
  }
})();
