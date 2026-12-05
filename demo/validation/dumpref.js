// the app's reference set as FASTA for Kraken 2 (kraken:taxid) and DADA2 (assignTaxonomy / addSpecies)
const K = require(require('path').join(__dirname, '..', 'kaiju16s', 'kaiju16s.js')), fs = require('fs');
const [dir, out] = process.argv.slice(2);
K.loadDB(async (n) => fs.readFileSync(dir + n, 'utf8')).then(({ db }) => {
  const m = db.meta;
  const kr = [], tx = [], sp = []; let org = 0;
  for (let r = 0; r < m.acc.length; r++) {
    const seq = db.seq(r), L = m.lineages[m.lin[r]];
    if (L[0] === 'Organelle') org++;
    kr.push('>' + m.acc[r] + '|kraken:taxid|' + m.taxid[r] + '\n' + seq);
    const g = L.slice(0, 6); let k = 6; while (k > 0 && !g[k - 1]) k--;
    tx.push('>' + g.slice(0, k).join(';') + ';\n' + seq);
    if (L[6]) sp.push('>' + m.acc[r] + ' ' + L[6] + '\n' + seq);
  }
  fs.writeFileSync(out + '/kraken_refs.fna', kr.join('\n') + '\n');
  fs.writeFileSync(out + '/dada2_train.fa', tx.join('\n') + '\n');
  fs.writeFileSync(out + '/dada2_species.fa', sp.join('\n') + '\n');
  console.log(m.acc.length, 'refs,', org, 'organelle');
});
