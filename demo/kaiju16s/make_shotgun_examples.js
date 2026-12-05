#!/usr/bin/env node
/* Shotgun metagenome example data: Illumina 2 x 150 bp reads simulated from real bacterial genomes
 * (NCBI RefSeq assemblies, chromosomes and plasmids) plus non-microbial "host" DNA.
 *
 *   node make_shotgun_examples.js <genomes-dir> <out-dir> [pairs-per-sample=25000] [--big=<pairs>] [--hifi=<reads-per-sample>]
 *
 * --hifi: PacBio HiFi-like reads instead (one file per sample, length ~ N(8 kb, 2 kb), at least 2 kb, 0.1 % errors:
 *         half substitutions, half single-base insertions / deletions; binned qualities), written to <out-dir>/pacbio/.
 *
 * Every read ID carries its true source after a space:  @A1:17 src=KP:2:153044:+  (genome, record, position, strand)
 * so detection can be checked read by read. Host reads: src=HOST.
 */
"use strict";
const fs = require("fs"), path = require("path"), zlib = require("zlib");
const [gdir, out] = process.argv.slice(2);
const pairs = Number(process.argv[4]) || 25000;
const big = (process.argv.find((a) => a.startsWith("--big=")) || "").slice(6);
const hifi = Number((process.argv.find((a) => a.startsWith("--hifi=")) || "").slice(7)) || 0;

const GENOMES = {
  KP: { file: "GCF_000240185.1_ASM24018v2", name: "Klebsiella pneumoniae HS11286" },
  EC: { file: "GCF_000005845.2_ASM584v2", name: "Escherichia coli K-12 MG1655" },
  EF: { file: "GCF_000007785.1_ASM778v1", name: "Enterococcus faecalis V583" },
  SA: { file: "GCF_000013425.1_ASM1342v1", name: "Staphylococcus aureus NCTC 8325" },
  AB: { file: "GCF_000021145.1_ASM2114v1", name: "Acinetobacter baumannii AB0057" },
  BS: { file: "GCF_000009045.1_ASM904v1", name: "Bacillus subtilis 168" },
  PM: { file: "GCF_000069965.1_ASM6996v1", name: "Proteus mirabilis HI4320" },
};
const SAMPLES = {            // cell fractions of the bacteria; HOST = share of all reads from non-microbial DNA
  LARVAE_A1: { group: "diet A", HOST: 0.3, comp: { KP: 30, EF: 25, PM: 20, EC: 15, BS: 10 } },
  LARVAE_A2: { group: "diet A", HOST: 0.3, comp: { KP: 25, EF: 30, PM: 15, EC: 20, BS: 10 } },
  LARVAE_B1: { group: "diet B", HOST: 0.3, comp: { AB: 30, BS: 25, SA: 20, EC: 15, EF: 10 } },
  LARVAE_B2: { group: "diet B", HOST: 0.3, comp: { AB: 25, BS: 30, SA: 15, EC: 20, EF: 10 } },
};

let seed = 777;
const rnd = () => (seed = (seed * 48271) % 2147483647) / 2147483647;
const COMP = { A: "T", C: "G", G: "C", T: "A", N: "N" };
const revcomp = (s) => { let o = ""; for (let i = s.length - 1; i >= 0; i--) o += COMP[s[i]] || "N"; return o; };
const gauss = () => { let u = 0; while (!u) u = rnd(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * rnd()); };

function loadGenome(tag) {
  const txt = zlib.gunzipSync(fs.readFileSync(path.join(gdir, GENOMES[tag].file + "_genomic.fna.gz"))).toString();
  const recs = [];
  for (const block of txt.split(">").slice(1)) {
    const nl = block.indexOf("\n"), head = block.slice(0, nl), seq = block.slice(nl + 1).replace(/\s+/g, "").toUpperCase().replace(/[^ACGT]/g, "A");
    const plasmid = /plasmid/i.test(head);
    recs.push({ head, seq, copies: plasmid ? (seq.length < 50000 ? 5 : 2) : 1 });   // small plasmids are present in more copies
  }
  const dna = recs.reduce((a, r) => a + r.seq.length * r.copies, 0);
  return { recs, dna };
}
function hostSeq(n) { let s = ""; for (let i = 0; i < n; i++) { const u = rnd(); s += u < 0.3 ? "A" : u < 0.6 ? "T" : u < 0.8 ? "G" : "C"; } return s; }   // GC ~40 %

function addErrors(s, quals) {
  let o = "", q = "";
  for (let i = 0; i < s.length; i++) {
    const p = 0.001 + 0.01 * (i / 150) ** 2;
    if (rnd() < p) { let b = "ACGT"[Math.floor(rnd() * 4)]; while (b === s[i]) b = "ACGT"[Math.floor(rnd() * 4)]; o += b; q += String.fromCharCode(33 + 10 + Math.floor(rnd() * 8)); }
    else { o += s[i]; q += String.fromCharCode(33 + Math.max(2, 38 - Math.round(12 * (i / 150) ** 2) - Math.floor(rnd() * 4))); }
  }
  return [o, q];
}

function simulate(name, spec, nPairs, G, sink) {
  const tags = Object.keys(spec.comp);
  const w = tags.map((t) => spec.comp[t] * G[t].dna), wt = w.reduce((a, b) => a + b, 0);
  let r1 = "", r2 = "";
  const parts1 = [], parts2 = [];
  for (let k = 1; k <= nPairs; k++) {
    const ins = Math.max(160, Math.min(600, Math.round(350 + 50 * gauss())));
    let frag, src;
    if (rnd() < spec.HOST) { frag = hostSeq(ins); src = "HOST"; }
    else {
      let u = rnd() * wt, i = 0; while (u > w[i]) { u -= w[i]; i++; }
      const g = G[tags[i]];
      let v = rnd() * g.dna, j = 0; while (v > g.recs[j].seq.length * g.recs[j].copies) { v -= g.recs[j].seq.length * g.recs[j].copies; j++; }
      const rec = g.recs[j].seq, pos = Math.floor(rnd() * Math.max(1, rec.length - ins));
      frag = rec.slice(pos, pos + ins);
      const strand = rnd() < 0.5 ? "+" : "-";
      if (strand === "-") frag = revcomp(frag);
      src = tags[i] + ":" + j + ":" + pos + ":" + strand;
    }
    const [a, qa] = addErrors(frag.slice(0, 150)), [b, qb] = addErrors(revcomp(frag).slice(0, 150));
    r1 += `@${name}:${k} src=${src}\n${a}\n+\n${qa}\n`;
    r2 += `@${name}:${k} src=${src}\n${b}\n+\n${qb}\n`;
    if (r1.length > 1 << 20) { if (sink) sink(r1, r2); else { parts1.push(r1); parts2.push(r2); } r1 = ""; r2 = ""; }
  }
  if (sink) { sink(r1, r2); return null; }
  parts1.push(r1); parts2.push(r2);
  return [parts1.join(""), parts2.join("")];
}

function hifiErrors(s) {
  let o = "", q = "";
  for (let i = 0; i < s.length; i++) {
    const u = rnd();
    if (u < 0.0005) { let b = "ACGT"[Math.floor(rnd() * 4)]; while (b === s[i]) b = "ACGT"[Math.floor(rnd() * 4)]; o += b; q += String.fromCharCode(33 + 15 + Math.floor(rnd() * 8)); }
    else if (u < 0.00075) { /* deletion */ }
    else if (u < 0.001) { o += s[i] + s[i]; q += String.fromCharCode(33 + 18, 33 + 18); }
    else { o += s[i]; q += "~"; }                        // HiFi files use few, binned quality values (here Q93, as many CCS files)
  }
  return [o, q];
}
function simulateHifi(name, spec, nReads, G) {
  const tags = Object.keys(spec.comp), w = tags.map((t) => spec.comp[t] * G[t].dna), wt = w.reduce((a, b) => a + b, 0), parts = [];
  for (let k = 1; k <= nReads; k++) {
    const L = Math.max(2000, Math.round(8000 + 2000 * gauss()));
    let frag, src;
    if (rnd() < spec.HOST) { frag = hostSeq(L); src = "HOST"; }
    else {
      let u = rnd() * wt, i = 0; while (u > w[i]) { u -= w[i]; i++; }
      const g = G[tags[i]];
      let v = rnd() * g.dna, j = 0; while (v > g.recs[j].seq.length * g.recs[j].copies) { v -= g.recs[j].seq.length * g.recs[j].copies; j++; }
      const rec = g.recs[j].seq, pos = Math.floor(rnd() * Math.max(1, rec.length - L));
      frag = rec.slice(pos, pos + L); const strand = rnd() < 0.5 ? "+" : "-"; if (strand === "-") frag = revcomp(frag);
      src = tags[i] + ":" + j + ":" + pos + ":" + strand;
    }
    const [s, q] = hifiErrors(frag);
    parts.push(`@${name}/${k}/ccs src=${src}\n${s}\n+\n${q}\n`);
  }
  return parts.join("");
}

const G = {}; for (const t of Object.keys(GENOMES)) G[t] = loadGenome(t);
fs.mkdirSync(out, { recursive: true });
if (hifi) {
  const od = path.join(out, "pacbio"); fs.mkdirSync(od, { recursive: true });
  for (const [name, spec] of Object.entries(SAMPLES)) {
    const txt = simulateHifi(name, spec, hifi, G);
    fs.writeFileSync(path.join(od, `${name}.fastq.gz.b64.txt`), zlib.gzipSync(Buffer.from(txt), { level: 9 }).toString("base64"));
  }
  console.log("written", Object.keys(SAMPLES).length, "HiFi samples x", hifi, "reads");
} else if (big) {
  const f1 = fs.openSync(path.join(out, "BIG_R1.fastq"), "w"), f2 = fs.openSync(path.join(out, "BIG_R2.fastq"), "w");
  simulate("BIG", SAMPLES.LARVAE_A1, Number(big), G, (a, b) => { fs.writeSync(f1, a); fs.writeSync(f2, b); });
  fs.closeSync(f1); fs.closeSync(f2);
  console.log("big sample:", big, "pairs");
} else {
  for (const [name, spec] of Object.entries(SAMPLES)) {
    const [a, b] = simulate(name, spec, pairs, G);
    for (const [suf, txt] of [["R1", a], ["R2", b]]) {
      fs.writeFileSync(path.join(out, `${name}_${suf}.fastq`), txt);
      // the demo page fetches gzip as base64 text (static hosting serves text files)
      fs.writeFileSync(path.join(out, `${name}_${suf}.fastq.gz.b64.txt`), zlib.gzipSync(Buffer.from(txt), { level: 9 }).toString("base64"));
    }
  }
  fs.writeFileSync(path.join(out, "examples.json"), JSON.stringify({ genomes: GENOMES, samples: SAMPLES, pairs }, null, 1));
  console.log("written", Object.keys(SAMPLES).length, "samples x", pairs, "pairs");
}
