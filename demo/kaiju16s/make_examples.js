#!/usr/bin/env node
/* Example datasets for the demo: reads simulated from real NCBI RefSeq 16S sequences,
 * so both the Kaiju-style classifier and the sequence-variant workflow have a known truth.
 *
 *   node make_examples.js <kaiju16s.js> <index-dir> <out-dir> [organelle-dir]
 *
 * The larvae also carry a few percent of feed-plant organelle reads (maize / soybean chloroplast 16S,
 * wheat / soybean mitochondrial 18S from RefSeq organelle genomes, extract_organelle_rrna.py output),
 * as real insect-gut 16S data does, so the demo shows how they are recognised.
 *
 * Six samples (two diet groups × two larvae, a ZymoBIOMICS-style mock, an extraction
 * blank) on three platforms:
 *   illumina/  V3–V4 (341F/805R in-silico PCR), 2 × 250 bp, error rising along the read
 *   pacbio/    full-length 27F–1492R, ~0.2 % errors, random orientation
 *   ont/       full-length 27F–1492R, ~2 % errors (substitutions and indels), random orientation
 */
"use strict";
const fs = require("fs"), path = require("path");
const K = require(path.resolve(process.argv[2]));

const SAMPLES = {
  LARVAE_A1: { group: "diet A", type: "sample", comp: { "Enterococcus faecalis": 30, "Morganella morganii": 20, "Providencia rettgeri": 15, "Klebsiella pneumoniae": 10, "Lactiplantibacillus plantarum": 10, "Paenalcaligenes hermetiae": 8, "Sphingobacterium multivorum": 5, "Ralstonia pickettii": 2, "chloroplast:Zea mays": 4, "mitochondria:Triticum aestivum": 1 } },
  LARVAE_A2: { group: "diet A", type: "sample", comp: { "Enterococcus faecalis": 22, "Morganella morganii": 26, "Providencia rettgeri": 12, "Klebsiella pneumoniae": 14, "Lactiplantibacillus plantarum": 6, "Paenalcaligenes hermetiae": 12, "Sphingobacterium multivorum": 6, "Cutibacterium acnes": 2, "chloroplast:Zea mays": 3 } },
  LARVAE_B1: { group: "diet B", type: "sample", comp: { "Acinetobacter radioresistens": 30, "Lysinibacillus boronitolerans": 20, "Bacillus subtilis": 15, "Enterococcus casseliflavus": 15, "Proteus mirabilis": 10, "Paenalcaligenes hermetiae": 8, "Ralstonia pickettii": 2, "chloroplast:Glycine max": 5, "mitochondria:Glycine max": 1 } },
  LARVAE_B2: { group: "diet B", type: "sample", comp: { "Acinetobacter radioresistens": 24, "Lysinibacillus boronitolerans": 26, "Bacillus subtilis": 10, "Enterococcus casseliflavus": 18, "Proteus mirabilis": 12, "Paenalcaligenes hermetiae": 8, "Cutibacterium acnes": 2, "chloroplast:Glycine max": 4 } },
  MOCK: { group: "", type: "positive", comp: Object.fromEntries(["Bacillus subtilis", "Enterococcus faecalis", "Escherichia coli", "Limosilactobacillus fermentum", "Listeria monocytogenes", "Pseudomonas aeruginosa", "Salmonella enterica", "Staphylococcus aureus"].map((s) => [s, 1])) },
  BLANK: { group: "", type: "negative", comp: { "Cutibacterium acnes": 45, "Ralstonia pickettii": 35, "Bradyrhizobium elkanii": 20 } },
};
const READS = { illumina: 1000, pacbio: 400, ont: 400 };
const BLANK_FRACTION = 0.12;
const F341 = "CCTACGGGNGGCWGCAG", R805 = "GACTACHVGGGTATCTAATCC";
const F27 = "AGRGTTYGATYMTGGCTCAG", R1492 = "RGYTACCTTGTTACGACTT";
const IUPAC = { A: "A", C: "C", G: "G", T: "T", R: "AG", Y: "CT", S: "CG", W: "AT", K: "GT", M: "AC", B: "CGT", D: "AGT", H: "ACT", V: "ACG", N: "ACGT" };

let seed = 20261121;
const rnd = () => (seed = (seed * 48271) % 2147483647) / 2147483647;
const pick = (s) => s[Math.floor(rnd() * s.length)];
const concrete = (p) => p.split("").map((c) => pick(IUPAC[c])).join("");

function findPrimer(seq, primer, maxMis) {
  let best = -1, bestMis = maxMis + 1;
  for (let i = 0; i + primer.length <= seq.length; i++) {
    let mis = 0;
    for (let j = 0; j < primer.length && mis < bestMis; j++) if (!IUPAC[primer[j]].includes(seq[i + j])) mis++;
    if (mis < bestMis) { bestMis = mis; best = i; }
  }
  return best;
}

function mutate(seq, rate, indelShare) {
  let out = "", errs = [];
  for (let i = 0; i < seq.length; i++) {
    const r = typeof rate === "function" ? rate(i) : rate;
    const u = rnd();
    if (u < r) {
      const v = rnd();
      if (v < indelShare / 2) { errs.push(out.length); continue; }                   // deletion
      if (v < indelShare) { out += pick("ACGT"); errs.push(out.length - 1); out += seq[i]; continue; } // insertion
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
    const v = errs.has(i) ? bad + Math.floor(rnd() * 6) : Math.max(2, base - Math.floor(rnd() * 6));
    q += String.fromCharCode(33 + Math.min(93, v));
  }
  return q;
}

(async () => {
  const { db } = await K.loadDB(async (n) => fs.readFileSync(path.join(process.argv[3], n), "utf8"));
  const out = process.argv[4];
  const refOf = {};
  const organelles = {};
  if (process.argv[5]) for (const f of fs.readdirSync(process.argv[5]).filter((f) => f.endsWith(".tsv")))
    for (const line of fs.readFileSync(path.join(process.argv[5], f), "utf8").split("\n")) {
      const [kind, acc, , org, , seq] = line.split("\t");
      if (seq && !organelles[kind + ":" + org]) organelles[kind + ":" + org] = { acc, seq: seq.toUpperCase().replace(/[^ACGT]/g, "A"), lineage: ["Organelle", kind === "chloroplast" ? "Chloroplast" : "Mitochondria", org] };
    }
  for (const s of Object.values(SAMPLES)) for (const sp of Object.keys(s.comp)) {
    if (refOf[sp]) continue;
    if (sp.includes(":")) {
      if (!organelles[sp]) { if (process.argv[5]) throw new Error("organelle gene not found: " + sp); for (const t of Object.values(SAMPLES)) delete t.comp[sp]; continue; }
      refOf[sp] = organelles[sp]; continue;
    }
    const r = db.meta.acc.map((_, i) => i).filter((i) => db.lineage(i)[6] === sp).sort((a, b) => db.meta.len[b] - db.meta.len[a])[0];
    if (r === undefined) throw new Error("not in the index: " + sp);
    refOf[sp] = { r, seq: db.seq(r), acc: db.meta.acc[r], lineage: db.lineage(r) };
  }
  // V3–V4 amplicon per species (in-silico PCR)
  for (const [sp, o] of Object.entries(refOf)) {
    const f = findPrimer(o.seq, F341, 3), rr = findPrimer(K.revcomp(o.seq), R805, 3);
    if (f < 0 || rr < 0) throw new Error("V3–V4 primers not found in " + sp);
    if (o.seq.length - rr - f > 600) throw new Error("V3–V4 amplicon too long in " + sp);
    o.v34 = o.seq.slice(f + F341.length, o.seq.length - rr - R805.length);
  }
  const truth = {};
  for (const pf of ["illumina", "pacbio", "ont"]) {
    fs.mkdirSync(path.join(out, pf), { recursive: true });
    for (const [name, s] of Object.entries(SAMPLES)) {
      const n = Math.round(READS[pf] * (s.type === "negative" ? BLANK_FRACTION : 1));
      const pool = []; for (const [sp, w] of Object.entries(s.comp)) for (let k = 0; k < w; k++) pool.push(sp);
      const counts = {};
      let r1 = "", r2 = "", se = "";
      for (let k = 1; k <= n; k++) {
        const sp = pick(pool); counts[sp] = (counts[sp] || 0) + 1;
        const o = refOf[sp];
        if (pf === "illumina") {
          const amp = concrete(F341) + o.v34 + K.revcomp(concrete(R805));
          const rate = (i) => 0.002 + 0.012 * (i / 250) ** 2;
          const a = mutate(amp.slice(0, 250), rate, 0), b = mutate(K.revcomp(amp).slice(0, 250), (i) => 1.4 * rate(i), 0);
          const qf = (i) => 38 - Math.round(14 * (i / 250) ** 2);
          r1 += `@${name}:${k} 1:N:0\n${a.seq}\n+\n${quals(a.seq.length, a.errs, qf, 12)}\n`;
          r2 += `@${name}:${k} 2:N:0\n${b.seq}\n+\n${quals(b.seq.length, b.errs, (i) => qf(i) - 2, 10)}\n`;
        } else {
          let amp = concrete(F27) + o.seq + K.revcomp(concrete(R1492));
          if (rnd() < 0.5) amp = K.revcomp(amp);
          const m = pf === "pacbio" ? mutate(amp, 0.002, 0.6) : mutate(amp, 0.02, 0.5);
          const q = pf === "pacbio" ? quals(m.seq.length, m.errs, 60, 12) : quals(m.seq.length, m.errs, 22, 6);
          se += `@${name}/${k}/ccs\n${m.seq}\n+\n${q}\n`;
        }
      }
      if (pf === "illumina") {
        fs.writeFileSync(path.join(out, pf, `${name}_R1.fastq.txt`), r1);
        fs.writeFileSync(path.join(out, pf, `${name}_R2.fastq.txt`), r2);
      } else fs.writeFileSync(path.join(out, pf, `${name}.fastq.txt`), se);
      truth[pf + "/" + name] = counts;
    }
  }
  const meta = { samples: Object.fromEntries(Object.entries(SAMPLES).map(([k, v]) => [k, { group: v.group, type: v.type }])),
                 references: Object.fromEntries(Object.entries(refOf).map(([sp, o]) => [sp, { accession: o.acc, lineage: o.lineage }])),
                 primers: { illumina: [F341, R805], longread: [F27, R1492] }, truth };
  fs.writeFileSync(path.join(out, "examples.json"), JSON.stringify(meta, null, 1));
  console.log("written", Object.keys(truth).length, "files; species", Object.keys(refOf).length);
})().catch((e) => { console.error(e.message); process.exit(1); });
