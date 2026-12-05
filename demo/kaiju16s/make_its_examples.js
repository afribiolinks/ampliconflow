#!/usr/bin/env node
/* Fungal ITS example data for the demo: reads simulated from real NCBI RefSeq ITS sequences.
 *
 *   node make_its_examples.js <kaiju16s.js> <its-index-dir> <out-dir>
 *
 * Six samples (two diet groups × two larvae, a fungal mock community, an extraction blank):
 *   illumina/  ITS2 region (last ~330 bases of the RefSeq ITS record), 2 × 250 bp, primers already removed
 *   pacbio/    full ITS1-5.8S-ITS2, ~0.2 % errors, random orientation
 *   ont/       full ITS, ~2 % errors (substitutions and indels), random orientation
 */
"use strict";
const fs = require("fs"), path = require("path");
const K = require(path.resolve(process.argv[2]));

const SAMPLES = {
  LARVAE_A1: { group: "diet A", type: "sample", comp: { "Pichia kudriavzevii": 30, "Diutina rugosa": 20, "Trichosporon asahii": 15, "Candida tropicalis": 10, "Debaryomyces hansenii": 10, "Kluyveromyces marxianus": 8, "Meyerozyma guilliermondii": 5 } },
  LARVAE_A2: { group: "diet A", type: "sample", comp: { "Pichia kudriavzevii": 24, "Diutina rugosa": 26, "Trichosporon asahii": 12, "Candida tropicalis": 14, "Debaryomyces hansenii": 8, "Kluyveromyces marxianus": 10, "Malassezia restricta": 2 } },
  LARVAE_B1: { group: "diet B", type: "sample", comp: { "Clavispora lusitaniae": 25, "Rhodotorula mucilaginosa": 20, "Pichia kudriavzevii": 15, "Penicillium chrysogenum": 10, "Aspergillus flavus": 10, "Mucor circinelloides": 10, "Trichosporon asahii": 8, "Cladosporium cladosporioides": 2 } },
  LARVAE_B2: { group: "diet B", type: "sample", comp: { "Clavispora lusitaniae": 20, "Rhodotorula mucilaginosa": 26, "Pichia kudriavzevii": 12, "Penicillium chrysogenum": 12, "Aspergillus flavus": 8, "Mucor circinelloides": 14, "Trichosporon asahii": 6, "Malassezia restricta": 2 } },
  MOCK: { group: "", type: "positive", comp: Object.fromEntries(["Saccharomyces cerevisiae", "Cryptococcus neoformans", "Aspergillus niger", "Candida tropicalis", "Debaryomyces hansenii", "Penicillium chrysogenum"].map((s) => [s, 1])) },
  BLANK: { group: "", type: "negative", comp: { "Malassezia restricta": 45, "Cladosporium cladosporioides": 35, "Penicillium chrysogenum": 20 } },
};
const READS = { illumina: 1000, pacbio: 400, ont: 400 };
const BLANK_FRACTION = 0.12;

let seed = 20261123;
const rnd = () => (seed = (seed * 48271) % 2147483647) / 2147483647;
const pick = (s) => s[Math.floor(rnd() * s.length)];
function mutate(seq, rate, indelShare) {
  let out = "", errs = [];
  for (let i = 0; i < seq.length; i++) {
    const r = typeof rate === "function" ? rate(i) : rate, u = rnd();
    if (u < r) {
      const v = rnd();
      if (v < indelShare / 2) { errs.push(out.length); continue; }
      if (v < indelShare) { out += pick("ACGT"); errs.push(out.length - 1); out += seq[i]; continue; }
      let b = pick("ACGT"); while (b === seq[i]) b = pick("ACGT");
      out += b; errs.push(out.length - 1); continue;
    }
    out += seq[i];
  }
  return { seq: out, errs: new Set(errs) };
}
function quals(len, errs, good, bad) {
  let q = "";
  for (let i = 0; i < len; i++) {
    const base = typeof good === "function" ? good(i) : good;
    q += String.fromCharCode(33 + Math.min(93, errs.has(i) ? bad + Math.floor(rnd() * 6) : Math.max(2, base - Math.floor(rnd() * 6))));
  }
  return q;
}

(async () => {
  const { db } = await K.loadDB(async (n) => fs.readFileSync(path.join(process.argv[3], n), "utf8"));
  const out = process.argv[4];
  const refOf = {};
  for (const s of Object.values(SAMPLES)) for (const sp of Object.keys(s.comp)) {
    if (refOf[sp]) continue;
    const r = db.meta.acc.map((_, i) => i).filter((i) => db.lineage(i)[6] === sp).sort((a, b) => db.meta.len[b] - db.meta.len[a])[0];
    if (r === undefined) throw new Error("not in the ITS index: " + sp);
    const seq = db.seq(r);
    refOf[sp] = { seq, its2: seq.slice(Math.max(0, seq.length - 330)), acc: db.meta.acc[r], lineage: db.lineage(r) };
  }
  const truth = {};
  for (const pf of ["illumina", "pacbio", "ont"]) {
    fs.mkdirSync(path.join(out, pf), { recursive: true });
    for (const [name, s] of Object.entries(SAMPLES)) {
      const n = Math.round(READS[pf] * (s.type === "negative" ? BLANK_FRACTION : 1));
      const pool = []; for (const [sp, w] of Object.entries(s.comp)) for (let k = 0; k < w; k++) pool.push(sp);
      const counts = {}; let r1 = "", r2 = "", se = "";
      for (let k = 1; k <= n; k++) {
        const sp = pick(pool); counts[sp] = (counts[sp] || 0) + 1;
        const o = refOf[sp];
        if (pf === "illumina") {
          const amp = o.its2, rate = (i) => 0.002 + 0.012 * (i / 250) ** 2;
          const a = mutate(amp.slice(0, 250), rate, 0), b = mutate(K.revcomp(amp).slice(0, 250), (i) => 1.4 * rate(i), 0);
          const qf = (i) => 38 - Math.round(14 * (i / 250) ** 2);
          r1 += `@${name}:${k} 1:N:0\n${a.seq}\n+\n${quals(a.seq.length, a.errs, qf, 12)}\n`;
          r2 += `@${name}:${k} 2:N:0\n${b.seq}\n+\n${quals(b.seq.length, b.errs, (i) => qf(i) - 2, 10)}\n`;
        } else {
          let amp = o.seq; if (rnd() < 0.5) amp = K.revcomp(amp);
          const m = pf === "pacbio" ? mutate(amp, 0.002, 0.6) : mutate(amp, 0.02, 0.5);
          se += `@${name}/${k}/ccs\n${m.seq}\n+\n${pf === "pacbio" ? quals(m.seq.length, m.errs, 60, 12) : quals(m.seq.length, m.errs, 22, 6)}\n`;
        }
      }
      if (pf === "illumina") { fs.writeFileSync(path.join(out, pf, `${name}_R1.fastq.txt`), r1); fs.writeFileSync(path.join(out, pf, `${name}_R2.fastq.txt`), r2); }
      else fs.writeFileSync(path.join(out, pf, `${name}.fastq.txt`), se);
      truth[pf + "/" + name] = counts;
    }
  }
  fs.writeFileSync(path.join(out, "examples.json"), JSON.stringify({ samples: Object.fromEntries(Object.entries(SAMPLES).map(([k, v]) => [k, { group: v.group, type: v.type }])),
    references: Object.fromEntries(Object.entries(refOf).map(([sp, o]) => [sp, { accession: o.acc, lineage: o.lineage }])), truth }, null, 1));
  console.log("written", Object.keys(truth).length, "files; species", Object.keys(refOf).length);
})().catch((e) => { console.error(e.message); process.exit(1); });
