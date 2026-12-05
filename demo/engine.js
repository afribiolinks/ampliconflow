/* ampliconflow demo engine — a simplified amplicon workflow that runs in the browser.
 * Steps mirror the full pipeline (quality filter → merge pairs → primer removal →
 * denoise → chimera check → taxonomy → contaminant screen → diversity) with lighter methods.
 * Pure functions; no DOM. Exported as AFE (browser global) or module.exports (Node). */
(function (root) {
  "use strict";

  // ---------------------------------------------------------------- sequences
  const COMP = { A: "T", T: "A", G: "C", C: "G", U: "A", R: "Y", Y: "R", S: "S", W: "W", K: "M", M: "K",
                 B: "V", V: "B", D: "H", H: "D", N: "N" };
  function revcomp(s) { let o = ""; for (let i = s.length - 1; i >= 0; i--) o += COMP[s[i]] || "N"; return o; }
  function reverseStr(s) { return s.split("").reverse().join(""); }
  const IUPAC = { A: 1, C: 2, G: 4, T: 8, U: 8, R: 5, Y: 10, S: 6, W: 9, K: 12, M: 3, B: 14, D: 13, H: 11, V: 7, N: 15 };

  function parseFastq(text) {
    const lines = text.split(/\r?\n/);
    const reads = [];
    for (let i = 0; i + 3 < lines.length; i += 4) {
      if (!lines[i].startsWith("@")) {
        if (!lines[i].trim()) { i -= 3; continue; }
        throw new Error("not a FASTQ file (line " + (i + 1) + " does not start with @)");
      }
      // keep the read's own ID (first word of the header), as Kaiju's per-read output does
      reads.push({ id: lines[i].slice(1).trim().split(/\s+/)[0], seq: lines[i + 1].trim().toUpperCase(), qual: lines[i + 3].trim() });
    }
    return reads;
  }

  function parseFasta(text) {
    const out = []; let cur = null;
    for (const raw of text.split(/\r?\n/)) {
      const l = raw.trim();
      if (!l) continue;
      if (l[0] === ">") { cur = { header: l.slice(1), seq: "" }; out.push(cur); }
      else if (cur) cur.seq += l.toUpperCase();
    }
    return out;
  }

  function expectedErrors(qual) {
    let ee = 0;
    for (let i = 0; i < qual.length; i++) ee += Math.pow(10, -(qual.charCodeAt(i) - 33) / 10);
    return ee;
  }

  // primer anywhere in the first (maxOffset + len) bases, IUPAC-aware, ≤ maxMis mismatches.
  // maxClip (default 3): the primer may start up to that many bases before the read (its first bases
  // trimmed off by the sequencer or demultiplexer).
  function findPrimer(seq, primer, maxMis, maxOffset, maxClip = 3) {
    const L = primer.length;
    for (let off = -Math.min(maxClip, L - 8); off <= maxOffset && off + L <= seq.length; off++) {
      let mis = 0;
      for (let j = Math.max(0, -off); j < L; j++) {
        const a = IUPAC[primer[j]] || 15, b = IUPAC[seq[off + j]] || 0;
        if (!(a & b)) { if (++mis > maxMis) break; }
      }
      if (mis <= maxMis) return off + L;           // index just after the primer
    }
    return -1;
  }

  // ------------------------------------------------------------ pair merging
  // R1 and reverse-complemented R2 overlap at R1's 3' end. Seeds from R2's start
  // locate candidate overlaps quickly; the longest overlap with few mismatches wins.
  function mergePair(s1, q1, s2, q2, minOverlap) {
    const r2 = revcomp(s2), rq2 = reverseStr(q2);
    const L1 = s1.length;
    const cands = new Set();
    // seeds from the start and (for reads longer than the amplicon, which run into the adapter) the end of r2
    const L2 = r2.length, seeds = [0, 8, 16, 24, L2 - 12, L2 - 40, L2 - 80].filter((x, i, a) => x >= 0 && x + 12 <= L2 && a.indexOf(x) === i);
    for (const so of seeds) {
      const seed = r2.substr(so, 12);
      let p = s1.indexOf(seed);
      while (p >= 0) { const start = p - so; if (start > -L2) cands.add(start); p = s1.indexOf(seed, p + 1); }
    }
    let best = null;
    // start < 0: the amplicon is shorter than the reads (vsearch --fastq_allowmergestagger)
    const order = [...cands].filter((s) => s >= 0).sort((a, b) => a - b).concat([...cands].filter((s) => s < 0).sort((a, b) => b - a));
    for (const start of order) {
      const ov = start >= 0 ? Math.min(L1 - start, L2) : Math.min(L1, L2 + start);
      if (ov < minOverlap) continue;
      let mis = 0;
      if (start >= 0) { for (let k = 0; k < ov; k++) if (s1[start + k] !== r2[k]) mis++; }
      else { for (let k = 0; k < ov; k++) if (s1[k] !== r2[k - start]) mis++; }
      // like vsearch --fastq_mergepairs: at most 10 differences (and at most 10 % of the overlap)
      if (mis <= Math.min(10, Math.max(1, Math.floor(ov * 0.1)))) { best = { start, ov }; break; }
    }
    if (!best) return null;
    const { start, ov } = best;
    if (start < 0) {                      // staggered: keep only the overlap (the amplicon); both ends hang into adapters
      let seq = "", qual = "";
      for (let k = 0; k < ov; k++) {
        const a = s1[k], b = r2[k - start], qa = q1.charCodeAt(k), qb = rq2.charCodeAt(k - start);
        if (a === b || qa >= qb) { seq += a; qual += String.fromCharCode(Math.max(qa, qb)); } else { seq += b; qual += String.fromCharCode(qb); }
      }
      return { seq, qual, staggered: true };
    }
    let seq = s1.slice(0, start), qual = q1.slice(0, start);
    for (let k = 0; k < ov; k++) {
      const a = s1[start + k], b = r2[k], qa = q1.charCodeAt(start + k), qb = rq2.charCodeAt(k);
      if (a === b || qa >= qb) { seq += a; qual += String.fromCharCode(Math.max(qa, qb)); }
      else { seq += b; qual += String.fromCharCode(qb); }
    }
    seq += r2.slice(ov); qual += rq2.slice(ov);
    return { seq, qual };
  }

  // ------------------------------------------------------- per-sample reads
  // Returns {counts: Map(seq -> n), track: {...}} for one sample.
  // acc (optional) carries counts and tracking across calls, so a sample can be fed batch by batch while it
  // is streamed from disk (the reads themselves are not kept: only the unique sequences and their counts)
  async function processSample(sample, opts, yieldFn, acc) {
    const t = acc ? acc.track : { input: 0, filtered: 0, merged: 0, primers: 0 };
    const counts = acc ? acc.counts : new Map();
    const F = opts.primerF, R = opts.primerR, hasPrimers = !!(F && R);
    const rcR = hasPrimers ? revcomp(R) : "";
    const maxMis = opts.primerMismatch;
    const add = (s) => counts.set(s, (counts.get(s) || 0) + 1);

    const trimBoth = (seq) => {           // F at the start, rc(R) at the end
      if (!hasPrimers) return seq;
      const a = findPrimer(seq, F, maxMis, 10);
      if (a < 0) return null;
      const tailEnd = findPrimer(revcomp(seq), R, maxMis, 10);   // position from the 3' end
      if (tailEnd < 0) return null;
      const b = seq.length - tailEnd;
      return b > a ? seq.slice(a, b) : null;
    };

    if (opts.platform === "illumina") {
      const n = Math.min(sample.r1.length, sample.r2.length);
      for (let i = 0; i < n; i++) {
        if (yieldFn && i % 2000 === 0) await yieldFn();
        t.input++;
        let a = sample.r1[i], b = sample.r2[i];
        if (opts.trunc1 || opts.trunc2) {           // as DADA2 truncLen: shorter reads are discarded
          if ((opts.trunc1 && a.seq.length < opts.trunc1) || (opts.trunc2 && b.seq.length < opts.trunc2)) continue;
          if (opts.trunc1) a = { seq: a.seq.slice(0, opts.trunc1), qual: a.qual.slice(0, opts.trunc1) };
          if (opts.trunc2) b = { seq: b.seq.slice(0, opts.trunc2), qual: b.qual.slice(0, opts.trunc2) };
        }
        if (a.seq.includes("N") || b.seq.includes("N")) continue;
        if (expectedErrors(a.qual) > opts.maxEE || expectedErrors(b.qual) > opts.maxEE) continue;
        t.filtered++;
        const m = mergePair(a.seq, a.qual, b.seq, b.qual, 12);
        if (!m) continue;
        t.merged++;
        const ins = trimBoth(m.seq);
        if (!ins || ins.length < opts.minLen) continue;
        t.primers++;
        add(ins);
      }
    } else {
      for (let i = 0; i < sample.r1.length; i++) {
        if (yieldFn && i % 500 === 0) await yieldFn();
        t.input++;
        let { seq, qual } = sample.r1[i];
        if (expectedErrors(qual) > opts.lrMaxEERate * seq.length) continue;
        t.filtered++;
        t.merged++;                                  // no pairs to merge
        let ins = trimBoth(seq);
        if (!ins && hasPrimers) ins = trimBoth(revcomp(seq));   // either orientation
        if (!ins || ins.length < opts.minLen || (opts.maxLen && ins.length > opts.maxLen)) continue;
        t.primers++;
        add(ins);
      }
    }
    return { counts, track: t };
  }

  // Truncation lengths for Illumina pairs, chosen like FIGARO (Sasada et al. 2020): the pair of lengths that
  // keeps (within 2%) the most read pairs within maxEE expected errors per read while still overlapping by >= minOverlap
  // over the longest amplicons (99th percentile of merged lengths of untruncated pairs).
  function chooseTruncation(samples, maxEE, minOverlap) {
    const pairs = [];
    for (const s of samples) { const n = Math.min(s.r1.length, s.r2.length), step = Math.max(1, Math.floor(n / 400)); for (let i = 0; i < n; i += step) pairs.push([s.r1[i], s.r2[i]]); }
    if (pairs.length < 50 || !pairs[0][0].qual) return null;
    const lens = [];
    for (const [a, b] of pairs.slice(0, 3000)) { const m = mergePair(a.seq, a.qual, b.seq, b.qual, 12); if (m) lens.push(m.seq.length); }
    if (lens.length < 30) return null;
    lens.sort((x, y) => x - y);
    const amp = lens[Math.floor(lens.length * 0.99)], need = amp + minOverlap;
    const L1 = Math.min(...pairs.map((p) => p[0].seq.length)), L2 = Math.min(...pairs.map((p) => p[1].seq.length));
    const maxL1 = Math.max(...pairs.map((p) => p[0].seq.length)), maxL2 = Math.max(...pairs.map((p) => p[1].seq.length));
    // cumulative expected errors along each read
    const cum = (q) => { const c = new Float64Array(q.length + 1); for (let i = 0; i < q.length; i++) c[i + 1] = c[i] + Math.pow(10, -(q.charCodeAt(i) - 33) / 10); return c; };
    const c1 = pairs.map((p) => cum(p[0].qual)), c2 = pairs.map((p) => cum(p[1].qual));
    // shorter reads always pass the error filter more often; keep the longest lengths that lose at most
    // 2% of pairs compared with the best (longer overlaps merge more reliably)
    const opts = [];
    for (let t1 = maxL1; t1 >= 100; t1 -= 5) for (let t2 = maxL2; t2 >= 100; t2 -= 5) {
      if (t1 + t2 < need) break;
      let kept = 0;
      for (let k = 0; k < pairs.length; k++) if (c1[k].length > t1 && c2[k].length > t2 && c1[k][t1] <= maxEE && c2[k][t2] <= maxEE) kept++;
      opts.push({ t1, t2, kept });
    }
    if (!opts.length) return null;
    const top = Math.max(...opts.map((o) => o.kept));
    const best = opts.filter((o) => o.kept >= top - 0.02 * pairs.length).sort((x, y) => y.t1 + y.t2 - (x.t1 + x.t2) || y.kept - x.kept)[0];
    return { trunc1: best.t1 >= maxL1 && L1 === maxL1 ? 0 : best.t1, trunc2: best.t2 >= maxL2 && L2 === maxL2 ? 0 : best.t2, kept: best.kept / pairs.length, amplicon: amp };
  }

  // ------------------------------------------------------------- denoising
  function hamming(a, b, cap) {
    if (a.length !== b.length) return Infinity;
    let d = 0;
    for (let i = 0; i < a.length; i++) if (a[i] !== b[i] && ++d > cap) return Infinity;
    return d;
  }

  // Edit distance (substitutions + insertions + deletions) within a diagonal band;
  // Infinity as soon as it must exceed maxD. Cost ~ length × (2·maxD + 1).
  function bandedEdit(a, b, maxD) {
    const n = a.length, m = b.length;
    if (Math.abs(n - m) > maxD) return Infinity;
    const INF = 1 << 29;
    if (!bandedEdit.buf || bandedEdit.buf[0].length < m + 2) bandedEdit.buf = [new Int32Array(m + 2048), new Int32Array(m + 2048)];
    let prev = bandedEdit.buf[0], cur = bandedEdit.buf[1];
    prev.fill(INF, 0, m + 2); cur.fill(INF, 0, m + 2);
    for (let j = 0; j <= Math.min(m, maxD); j++) prev[j] = j;
    for (let i = 1; i <= n; i++) {
      const lo = Math.max(1, i - maxD), hi = Math.min(m, i + maxD);
      cur[lo - 1] = lo - 1 === 0 ? i : INF;
      let rowMin = cur[lo - 1];
      const ca = a.charCodeAt(i - 1);
      for (let j = lo; j <= hi; j++) {
        let v = prev[j - 1] + (ca === b.charCodeAt(j - 1) ? 0 : 1);
        const del = prev[j] + 1, ins = cur[j - 1] + 1;
        if (del < v) v = del;
        if (ins < v) v = ins;
        cur[j] = v;
        if (v < rowMin) rowMin = v;
      }
      cur[hi + 1] = INF;
      if (rowMin > maxD) return Infinity;
      const t = prev; prev = cur; cur = t;
    }
    return prev[m] <= maxD ? prev[m] : Infinity;
  }

  // 12-letter words as integers (2 bits per base); words with other letters are skipped
  const BASE2 = { A: 0, C: 1, G: 2, T: 3 };
  function kmerCodes(seq, k) {
    const out = [];
    const mask = (1 << (2 * k)) - 1;
    let code = 0, valid = 0;
    for (let i = 0; i < seq.length; i++) {
      const b = BASE2[seq[i]];
      if (b === undefined) { valid = 0; code = 0; continue; }
      code = ((code << 2) | b) & mask;
      if (++valid >= k) out.push(code);
    }
    return out;
  }

  // Index of sequences for fast "closest sequence" lookups. Only a fixed quarter of the
  // 12-letter words is indexed (chosen by the word's value, so the same words are picked
  // in every sequence despite insertions or deletions), and words found in very many
  // sequences (conserved 16S regions) are ignored at query time: the variable regions
  // decide. Up to three candidates are then confirmed with a banded alignment.
  const keepWord = (c) => ((Math.imul(c, 0x9e3779b1) >>> 0) & 3) === 0;
  class SeqIndex {
    constructor(k) { this.k = k; this.map = new Map(); this.seqs = []; }
    add(seq) {
      const id = this.seqs.length;
      this.seqs.push(seq);
      (this.full || (this.full = [])).push(Int32Array.from(new Set(kmerCodes(seq, this.k))).sort());
      for (const c of new Set(kmerCodes(seq, this.k).filter(keepWord))) {
        let l = this.map.get(c);
        if (!l) this.map.set(c, (l = []));
        l.push(id);
      }
      return id;
    }
    nearest(seq, minId) {
      if (!this.seqs.length) return -1;
      const codes = [...new Set(kmerCodes(seq, this.k).filter(keepWord))];
      if (!codes.length) return -1;
      const common = Math.max(200, this.seqs.length * 0.05);   // skipping too many words splits real groups
      const shared = new Map();
      let used = 0;
      for (let ci = 0; ci < codes.length; ci += 2) {
        const c = codes[ci];
        const l = this.map.get(c);
        if (!l || l.length > common) continue;
        used++;
        for (const id of l) shared.set(id, (shared.get(id) || 0) + 1);
      }
      let cand;
      if (used === 0) {
        // every word is common (few sequences, or a conserved stretch only): rank all words
        for (const c of codes) { const l = this.map.get(c); if (l) for (const id of l) shared.set(id, (shared.get(id) || 0) + 1); }
      }
      cand = [...shared.entries()].sort((x, y) => y[1] - x[1]).slice(0, 8);
      const maxD = Math.floor(seq.length * (1 - minId));
      // Shared 12-letter words estimate identity (≈ fraction^(1/12)). Clear matches and
      // clear mismatches are decided by the estimate; only borderline ones are aligned.
      const q = Int32Array.from(new Set(kmerCodes(seq, this.k))).sort();
      const sharedFrac = (b) => { let i = 0, j = 0, n = 0; while (i < q.length && j < b.length) { if (q[i] === b[j]) { n++; i++; j++; } else if (q[i] < b[j]) i++; else j++; } return n / Math.max(1, Math.min(q.length, b.length)); };
      const est = cand.map(([id]) => ({ id, est: Math.pow(sharedFrac(this.full[id]), 1 / this.k) })).sort((a, b) => b.est - a.est);
      if (!est.length || est[0].est < minId - 0.01) return -1;
      if (est[0].est >= minId + 0.005 && (est.length < 2 || est[0].est - est[1].est > 0.003)) return est[0].id;
      let best = -1, bestD = Infinity;
      for (const { id, est: e } of est) {
        if (e < minId - 0.01 || e < est[0].est - 0.003) break;
        const d = bandedEdit(seq, this.seqs[id], Math.min(maxD, bestD - 1));
        if (d < bestD) { bestD = d; best = id; if (d === 0) break; }
      }
      return best;
    }
  }

  // UNOISE3-style: a unique sequence is an error of a more abundant "centroid" when it
  // differs by d bases and its abundance is below centroid × 1/2^(alpha·d + 1).
  async function denoise(pooled, opts, yieldFn) {
    const uniques = [...pooled.entries()].sort((x, y) => y[1] - x[1] || (x[0] < y[0] ? -1 : 1));
    const centroids = [];
    let k = 0;
    for (const [seq, size] of uniques) {
      if (size < opts.minSize) break;
      if (yieldFn && ++k % 200 === 0) await yieldFn();
      let noise = false;
      for (const c of centroids) {
        const d = hamming(seq, c.seq, 6);
        if (d === Infinity) continue;
        if (size / c.size <= 1 / Math.pow(2, opts.alpha * d + 1)) { noise = true; break; }
      }
      if (!noise) centroids.push({ seq, size });
    }
    return centroids;
  }

  // Long reads: almost every read carries an error, so exact copies are rare. Group
  // uniques greedily around the most abundant ones at ≥ 99 % identity and keep groups
  // whose total abundance reaches minSize (like vsearch --cluster_size --id 0.99).
  async function clusterGreedy(pooled, opts, yieldFn) {
    const uniques = [...pooled.entries()].sort((x, y) => y[1] - x[1] || (x[0] < y[0] ? -1 : 1));
    const idx = new SeqIndex(12);
    const sizes = [];
    let k = 0;
    for (const [seq, size] of uniques) {
      if (yieldFn && ++k % 100 === 0) await yieldFn();
      const hit = idx.nearest(seq, opts.clusterId);
      if (hit >= 0) sizes[hit] += size;
      else { idx.add(seq); sizes.push(size); }
    }
    return idx.seqs.map((seq, i) => ({ seq, size: sizes[i] }))
      .filter((c) => c.size >= opts.minSize).sort((a, b) => b.size - a.size);
  }

  // Two-parent chimera check, after DADA2's isBimera / removeBimeraDenovo: a variant is a
  // chimera when a prefix of one more abundant variant (>= 2x) plus a suffix of another
  // explains it with at most `allow` differences, while the closest single parent differs by
  // at least `minDist`. Parents are aligned (banded, with indels), so variants of different
  // lengths and long-read groups are handled; candidates are pre-selected by shared 8-letter
  // words in the left and right halves.
  // pre[i] = fewest edits aligning q[0..i) to some prefix of p (banded); total = q vs all of p
  function alignPrefixCost(q, p, band) {
    const n = q.length, m = p.length, B = band + Math.abs(n - m), INF = 1e9;
    let prev = new Int32Array(m + 1).fill(INF), cur = new Int32Array(m + 1).fill(INF);
    for (let j = 0; j <= Math.min(m, B); j++) prev[j] = j;
    const pre = new Int32Array(n + 1);
    pre[0] = 0;
    for (let i = 1; i <= n; i++) {
      const lo = Math.max(0, i - B), hi = Math.min(m, i + B);
      cur.fill(INF, Math.max(0, lo - 1), Math.min(m, hi + 1) + 1);
      let rowMin = INF;
      const qc = q.charCodeAt(i - 1);
      for (let j = lo; j <= hi; j++) {
        let v = prev[j] + 1;                                                   // gap in p
        if (j > 0) { const d = prev[j - 1] + (qc === p.charCodeAt(j - 1) ? 0 : 1); if (d < v) v = d; const g = cur[j - 1] + 1; if (g < v) v = g; }
        cur[j] = v; if (v < rowMin) rowMin = v;
      }
      pre[i] = rowMin;
      const t = prev; prev = cur; cur = t;
    }
    return { pre, total: prev[m] };
  }
  const revStr = (s) => s.split("").reverse().join("");
  function alignProfile(q, p, band) {
    const f = alignPrefixCost(q, p, band), r = alignPrefixCost(revStr(q), revStr(p), band);
    const n = q.length, suf = new Int32Array(n + 1);
    for (let i = 0; i <= n; i++) suf[i] = r.pre[n - i];                    // suf[i] = edits for q[i..n) vs a suffix of p
    return { pre: f.pre, suf, total: f.total };
  }
  function flagChimeras(centroids, opts) {
    const o = Object.assign({ fold: 2, maxCand: 6, k: 8 }, opts || {});
    const chim = new Set();
    const words = (s) => { const w = new Set(); for (let i = 0; i + o.k <= s.length; i++) w.add(s.slice(i, i + o.k)); return w; };
    const W = centroids.map((c) => ({ L: words(c.seq.slice(0, c.seq.length >> 1)), R: words(c.seq.slice(c.seq.length >> 1)), A: null }));
    for (let i = 0; i < centroids.length; i++) {
      const q = centroids[i].seq, n = q.length;
      const allow = n > 600 ? Math.max(1, Math.round(n * 0.002)) : 0;   // long reads: groups keep a few errors
      const minDist = allow + (allow ? 3 : 1);                            // DADA2: exact bimera ≠ parent; one-off needs distance 4
      const par = [];
      for (let j = 0; j < i; j++) if (centroids[j].size >= o.fold * centroids[i].size) par.push(j);
      if (par.length < 2) continue;
      const share = (set, other) => { let c = 0; for (const w of set) if (other.has(w)) c++; return c; };
      const qw = W[i], allW = (j) => (W[j].A || (W[j].A = new Set([...W[j].L, ...W[j].R])));
      const topL = par.map((j) => [j, share(qw.L, allW(j))]).sort((a, b) => b[1] - a[1]).slice(0, o.maxCand).map((x) => x[0]);
      const topR = par.map((j) => [j, share(qw.R, allW(j))]).sort((a, b) => b[1] - a[1]).slice(0, o.maxCand).map((x) => x[0]);
      const cand = [...new Set([...topL, ...topR])];
      const prof = new Map();
      for (const j of cand) prof.set(j, alignProfile(q, centroids[j].seq, Math.max(16, Math.round(n * 0.03))));
      let bestSingle = Infinity; for (const a of prof.values()) bestSingle = Math.min(bestSingle, a.total);
      if (bestSingle < minDist) continue;                                // a near copy of one parent: not a chimera
      let best = Infinity;
      for (const [j1, a1] of prof) for (const [j2, a2] of prof) {
        if (j1 === j2) continue;
        for (let x = 1; x < n; x++) { const v = a1.pre[x] + a2.suf[x]; if (v < best) best = v; }
      }
      if (best <= allow) chim.add(q);
    }
    return chim;
  }

  // map every read sequence to the closest ASV within 97 % identity (same length)
  async function buildTable(samples, asvs, yieldFn, indels) {
    const table = asvs.map(() => samples.map(() => 0));
    const cache = new Map();
    let index = null;
    if (indels) { index = new SeqIndex(12); for (const a of asvs) index.add(a.seq); }
    const lookup = (seq) => {
      if (cache.has(seq)) return cache.get(seq);
      if (index) { const i = index.nearest(seq, 0.97); cache.set(seq, i); return i; }
      let best = -1, bestD = Infinity;
      const cap = Math.floor(seq.length * 0.03);
      for (let i = 0; i < asvs.length; i++) {
        const d = hamming(seq, asvs[i].seq, Math.min(cap, bestD));
        if (d < bestD) { bestD = d; best = i; if (d === 0) break; }
      }
      cache.set(seq, best);
      return best;
    };
    let k = 0;
    for (let j = 0; j < samples.length; j++) {
      for (const [seq, n] of samples[j].counts) {
        if (yieldFn && ++k % 1000 === 0) await yieldFn();
        const i = lookup(seq);
        if (i >= 0) table[i][j] += n;
      }
    }
    return table;
  }

  // ------------------------------------------------------------- taxonomy
  const RANKS = ["kingdom", "phylum", "class", "order", "family", "genus", "species"];
  // identity thresholds for naming a rank (Yarza et al. 2014, 16S)
  const RANK_MIN_ID = [0.0, 0.75, 0.785, 0.82, 0.865, 0.945, 0.987];

  function parseLineage(header) {
    let lin;
    const m = header.match(/tax=([^;]*)/);
    if (m) {
      const map = { d: 0, k: 0, p: 1, c: 2, o: 3, f: 4, g: 5, s: 6 };
      lin = ["", "", "", "", "", "", ""];
      for (const item of m[1].split(",")) {
        const [r, name] = item.split(":");
        if (name && map[r] !== undefined) lin[map[r]] = name.replace(/_/g, " ");
      }
      return lin;
    }
    let text = header;
    const sp = header.indexOf(" ");
    if (sp > 0 && !header.slice(0, sp).includes(";")) text = header.slice(sp + 1);   // ">ID lineage"
    const parts = text.split(";").map((x) => x.trim().replace(/^[a-z]__/, "")).filter((x) => x);
    lin = RANKS.map((_, i) => parts[i] || "");
    return lin;
  }

  function kmerSet(seq, k) {
    const s = new Set();
    for (let i = 0; i + k <= seq.length; i++) s.add(seq.substr(i, k));
    return s;
  }

  function buildReference(fastaText) {
    const recs = parseFasta(fastaText).filter((r) => r.seq.length >= 50);
    if (!recs.length) throw new Error("the reference file contains no sequences");
    const K = 8, index = new Map();
    const refs = recs.map((r, i) => {
      const lin = parseLineage(r.header);
      for (const km of kmerSet(r.seq, K)) { let l = index.get(km); if (!l) index.set(km, (l = [])); l.push(i); }
      return { lin, seq: r.seq };
    });
    return { refs, index, K };
  }

  // k-mer containment c ≈ identity^k, so identity ≈ c^(1/k). Hits within 0.5 % of the best
  // vote; a rank is named when the identity passes its threshold and the hits agree.
  function classify(seq, ref) {
    const { refs, index, K } = ref;
    const q = kmerSet(seq, K);
    const shared = new Map();
    for (const km of q) { const l = index.get(km); if (l) for (const i of l) shared.set(i, (shared.get(i) || 0) + 1); }
    if (!shared.size) return { lin: ["", "", "", "", "", "", ""], identity: 0 };
    const scored = [...shared.entries()].map(([i, n]) => ({ i, id: Math.pow(n / q.size, 1 / K) })).sort((a, b) => b.id - a.id);
    const best = scored[0].id;
    const top = scored.filter((s) => s.id >= best - 0.005).slice(0, 20);
    const lin = [];
    for (let r = 0; r < RANKS.length; r++) {
      const names = new Set(top.map((s) => refs[s.i].lin[r]));
      if (best < RANK_MIN_ID[r] || names.size !== 1 || !refs[top[0].i].lin[r]) break;
      lin.push(refs[top[0].i].lin[r]);
    }
    while (lin.length < 7) lin.push("");
    return { lin, identity: best };
  }

  // ------------------------------------------------------------ statistics
  function mulberry32(seed) {
    return function () {
      seed |= 0; seed = (seed + 0x6d2b79f5) | 0;
      let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  // subsample counts to `depth` without replacement (seeded)
  function rarefy(vec, depth, rng) {
    const total = vec.reduce((a, b) => a + b, 0);
    if (total < depth) return null;
    const pool = new Int32Array(total);
    let p = 0;
    vec.forEach((n, i) => { for (let k = 0; k < n; k++) pool[p++] = i; });
    for (let i = 0; i < depth; i++) {                    // partial Fisher–Yates
      const j = i + Math.floor(rng() * (total - i));
      const tmp = pool[i]; pool[i] = pool[j]; pool[j] = tmp;
    }
    const out = new Array(vec.length).fill(0);
    for (let i = 0; i < depth; i++) out[pool[i]]++;
    return out;
  }

  function shannon(vec) {
    const t = vec.reduce((a, b) => a + b, 0);
    let h = 0;
    for (const x of vec) if (x > 0) { const p = x / t; h -= p * Math.log(p); }
    return h;
  }

  function brayCurtis(a, b) {
    let num = 0, den = 0;
    for (let i = 0; i < a.length; i++) { num += Math.abs(a[i] - b[i]); den += a[i] + b[i]; }
    return den ? num / den : 0;
  }

  // classical multidimensional scaling (PCoA): top two axes by power iteration
  function pcoa(D) {
    const n = D.length;
    const A = D.map((r) => r.map((d) => -0.5 * d * d));
    const rowM = A.map((r) => r.reduce((a, b) => a + b, 0) / n);
    const all = rowM.reduce((a, b) => a + b, 0) / n;
    const B = A.map((r, i) => r.map((v, j) => v - rowM[i] - rowM[j] + all));
    const trace = B.reduce((s, r, i) => s + Math.max(0, r[i]), 0);
    const axes = [], vals = [];
    let M = B.map((r) => r.slice());
    for (let ax = 0; ax < 2; ax++) {
      let v = Array.from({ length: n }, (_, i) => Math.sin(i + 1 + ax));
      let lambda = 0;
      for (let it = 0; it < 500; it++) {
        const w = M.map((r) => r.reduce((s, x, j) => s + x * v[j], 0));
        const norm = Math.hypot(...w) || 1;
        lambda = norm;
        v = w.map((x) => x / norm);
      }
      // sign convention: largest-magnitude coordinate positive (deterministic plots)
      const imax = v.reduce((bi, x, i) => (Math.abs(x) > Math.abs(v[bi]) ? i : bi), 0);
      if (v[imax] < 0) v = v.map((x) => -x);
      axes.push(v.map((x) => x * Math.sqrt(Math.max(lambda, 0))));
      vals.push(lambda);
      M = M.map((r, i) => r.map((x, j) => x - lambda * v[i] * v[j]));
    }
    return { coords: axes[0].map((x, i) => [x, axes[1][i]]), explained: vals.map((l) => (trace ? l / trace : 0)) };
  }

  // ------------------------------------------------------------- phylogeny (sequence variants)
  // Pairwise global edit distances (Myers' bit-parallel algorithm, blocks of 32), Jukes–Cantor
  // correction, neighbour-joining (Saitou & Nei 1987), midpoint root. Then Faith's PD and UniFrac.
  function editDistance(P, T) {
    const m = P.length, n = T.length;
    if (!m) return n; if (!n) return m;
    const W = Math.ceil(m / 32), code = { A: 0, C: 1, G: 2, T: 3 };
    const peq = [new Uint32Array(W), new Uint32Array(W), new Uint32Array(W), new Uint32Array(W)];
    for (let i = 0; i < m; i++) { const c = code[P[i]]; if (c != null) peq[c][i >> 5] |= 1 << (i & 31); }
    const Pv = new Uint32Array(W).fill(0xffffffff), Mv = new Uint32Array(W), zero = new Uint32Array(W);
    const hb = 1 << ((m - 1) & 31);
    let score = m;
    for (let j = 0; j < n; j++) {
      const c = code[T[j]], E = c == null ? zero : peq[c];
      let hin = 1;
      for (let b = 0; b < W; b++) {
        let Eq = E[b]; const pv = Pv[b], mv = Mv[b];
        const Xv = (Eq | mv) >>> 0;
        if (hin < 0) Eq |= 1;
        const Xh = (((((Eq & pv) >>> 0) + pv) >>> 0) ^ pv | Eq) >>> 0;
        let Ph = (mv | ~(Xh | pv)) >>> 0, Mh = (pv & Xh) >>> 0;
        const top = b === W - 1 ? hb : 0x80000000;
        const hout = (Ph & top) ? 1 : (Mh & top) ? -1 : 0;
        Ph = (Ph << 1) >>> 0; Mh = (Mh << 1) >>> 0;
        if (hin < 0) Mh |= 1; else if (hin > 0) Ph |= 1;
        Pv[b] = (Mh | ~(Xv | Ph)) >>> 0; Mv[b] = (Ph & Xv) >>> 0;
        hin = hout;
      }
      score += hin;
    }
    return score;
  }
  function jcDistance(a, b) {
    const p = editDistance(a, b) / ((a.length + b.length) / 2);
    return p >= 0.74 ? 3 : -0.75 * Math.log(1 - (4 / 3) * p);
  }
  // neighbour-joining on a distance matrix (array of Float64Array); returns an unrooted tree as edges
  function neighborJoining(D0) {
    const n = D0.length, edges = [];
    if (n === 1) return { n, edges, nodes: 1 };
    if (n === 2) return { n, edges: [[0, 1, Math.max(0, D0[0][1])]], nodes: 2 };
    const D = D0.map((r) => Float64Array.from(r));
    let active = Array.from({ length: n }, (_, i) => i), id = active.slice(), next = n;
    const R = new Float64Array(n);
    while (active.length > 2) {
      const k = active.length;
      for (const i of active) { let s = 0; for (const j of active) s += D[i][j]; R[i] = s; }
      let bi = -1, bj = -1, best = Infinity;
      for (let x = 0; x < k; x++) { const i = active[x]; for (let y = x + 1; y < k; y++) { const j = active[y]; const q = (k - 2) * D[i][j] - R[i] - R[j]; if (q < best) { best = q; bi = i; bj = j; } } }
      const dij = D[bi][bj], li = Math.max(0, 0.5 * dij + (R[bi] - R[bj]) / (2 * (k - 2))), lj = Math.max(0, dij - li);
      const u = next++;
      edges.push([id[bi], u, li], [id[bj], u, lj]);
      // the new node reuses slot bi
      for (const m of active) if (m !== bi && m !== bj) { const d = 0.5 * (D[bi][m] + D[bj][m] - dij); D[bi][m] = D[m][bi] = d; }
      id[bi] = u; active = active.filter((m) => m !== bj);
    }
    edges.push([id[active[0]], id[active[1]], Math.max(0, D[active[0]][active[1]])]);
    return { n, edges, nodes: next };
  }
  // root at the midpoint of the longest tip-to-tip path; returns {n, parent, len, children, order (postorder), root}
  function midpointRoot(t) {
    const N = t.nodes, adj = Array.from({ length: N }, () => []);
    for (const [a, b, l] of t.edges) { adj[a].push([b, l]); adj[b].push([a, l]); }
    const far = (s) => { const d = new Float64Array(N).fill(-1), prev = new Int32Array(N).fill(-1); d[s] = 0; const st = [s];
      while (st.length) { const v = st.pop(); for (const [w, l] of adj[v]) if (d[w] < 0) { d[w] = d[v] + l; prev[w] = v; st.push(w); } }
      let best = s; for (let i = 0; i < t.n; i++) if (d[i] > d[best]) best = i; return { best, d, prev }; };
    let rootA = 0, rootB = -1, posA = 0;
    if (t.n > 1) {
      const a = far(0).best, r = far(a), b = r.best, half = r.d[b] / 2;
      let v = b; while (r.prev[v] >= 0 && r.d[r.prev[v]] >= half) v = r.prev[v];
      // the midpoint lies on the edge between v (farther from a) and prev[v]
      rootB = v; rootA = r.prev[v]; posA = rootA < 0 ? 0 : half - r.d[rootA];
    }
    const parent = new Int32Array(N + 1).fill(-1), len = new Float64Array(N + 1), root = N;
    const children = Array.from({ length: N + 1 }, () => []);
    const hang = (start, from, l) => { parent[start] = root; len[start] = l; children[root].push(start); const st = [[start, from]];
      while (st.length) { const [v, p] = st.pop(); for (const [w, lw] of adj[v]) if (w !== p) { parent[w] = v; len[w] = lw; children[v].push(w); st.push([w, v]); } } };
    if (rootA < 0) { if (t.n === 1) { parent[0] = root; children[root].push(0); } }
    else { const lab = adj[rootA].find((x) => x[0] === rootB)[1]; hang(rootA, rootB, Math.max(0, posA)); hang(rootB, rootA, Math.max(0, lab - posA)); }
    const order = []; const st = [[root, 0]];
    while (st.length) { const top = st[st.length - 1]; if (top[1] < children[top[0]].length) { st.push([children[top[0]][top[1]++], 0]); } else { order.push(top[0]); st.pop(); } }
    return { n: t.n, parent, len, children, order, root };
  }
  function buildTree(seqs, onProgress) {
    const n = seqs.length, D = Array.from({ length: n }, () => new Float64Array(n));
    for (let i = 0; i < n; i++) { for (let j = i + 1; j < n; j++) D[i][j] = D[j][i] = jcDistance(seqs[i], seqs[j]); if (onProgress && i % 20 === 0) onProgress(i / n); }
    return midpointRoot(neighborJoining(D));
  }
  function newick(T, names) {
    const f = (v) => (v < T.n ? names[v].replace(/[(),:;\s]/g, "_") : "(" + T.children[v].map((c) => f(c) + ":" + T.len[c].toFixed(6)).join(",") + ")");
    return f(T.root) + ";";
  }
  // Faith's PD: total branch length connecting the present tips to the root (as picante pd(include.root = TRUE))
  function faithPD(T, counts) {
    const on = new Uint8Array(T.parent.length); let pd = 0;
    for (let i = 0; i < T.n; i++) if (counts[i] > 0) { let v = i; while (v !== T.root && !on[v]) { on[v] = 1; pd += T.len[v]; v = T.parent[v]; } }
    return pd;
  }
  // UniFrac distance matrix between samples (counts[s][tip]): unweighted, or weighted normalised (Lozupone et al. 2007)
  function unifrac(T, counts, weighted) {
    const S = counts.length, N = T.parent.length, tot = counts.map((c) => c.reduce((a, b) => a + b, 0) || 1);
    const below = Array.from({ length: N }, () => new Float64Array(S));
    for (const v of T.order) { if (v < T.n) for (let s = 0; s < S; s++) below[v][s] = counts[s][v] / tot[s]; if (v !== T.root) { const p = T.parent[v]; for (let s = 0; s < S; s++) below[p][s] += below[v][s]; } }
    const depth = new Float64Array(N); for (let k = T.order.length - 1; k >= 0; k--) { const v = T.order[k]; if (v !== T.root) depth[v] = depth[T.parent[v]] + T.len[v]; }
    const out = Array.from({ length: S }, () => new Array(S).fill(0));
    for (let a = 0; a < S; a++) for (let b = a + 1; b < S; b++) {
      let num = 0, den = 0;
      for (const v of T.order) { if (v === T.root) continue; const pa = below[v][a], pb = below[v][b], L = T.len[v];
        if (weighted) num += L * Math.abs(pa - pb);
        else if (pa > 0 || pb > 0) { den += L; if (!(pa > 0 && pb > 0)) num += L; } }
      if (weighted) for (let i = 0; i < T.n; i++) den += depth[i] * (counts[a][i] / tot[a] + counts[b][i] / tot[b]);
      out[a][b] = out[b][a] = den > 0 ? num / den : 0;
    }
    return out;
  }

  // ------------------------------------------------------------- full run
  async function run(input, opts, progress) {
    const yieldFn = () => new Promise((r) => setTimeout(r, 0));
    const step = async (name, detail) => { progress && progress(name, detail); await yieldFn(); };

    await step("reads", "Filtering, merging and removing primers");
    const per = input.per || [];             // input.per: counts already collected while streaming
    if (!input.per) for (let j = 0; j < input.samples.length; j++) {
      progress && progress("reads", "Sample " + (j + 1) + " of " + input.samples.length + ": " + input.samples[j].name);
      per.push(await processSample(input.samples[j], opts, yieldFn));
    }

    await step("denoise", "Finding sequence variants");
    const pooled = new Map();
    for (const p of per) for (const [s, n] of p.counts) pooled.set(s, (pooled.get(s) || 0) + n);
    let centroids = opts.platform === "illumina" ? await denoise(pooled, opts, yieldFn)
                                                 : await clusterGreedy(pooled, opts, yieldFn);
    const chim = flagChimeras(centroids);
    const nChim = chim.size;
    centroids = centroids.filter((c) => !chim.has(c.seq));
    if (!centroids.length) {
      const inp = per.reduce((s, p) => s + p.track.input, 0), ok = per.reduce((s, p) => s + p.track.primers, 0);
      throw new Error("No sequence variants were found (" + ok + " of " + inp + " reads passed the quality filter, merging and primer removal). Check the primer sequences and the platform, or lower the minimum abundance." +
        (ok < 0.2 * inp ? " If the run's quality is low (many reads fail the filter or do not merge), use “Classify every read” instead: it uses read 1 when a pair does not merge." : ""));
    }

    progress && progress("denoise", "Counting reads per variant");
    const table = await buildTable(per, centroids, yieldFn, opts.platform !== "illumina");
    const order = centroids.map((_, i) => i).sort((a, b) => table[b].reduce((x, y) => x + y, 0) - table[a].reduce((x, y) => x + y, 0));
    let asvs = order.map((i, r) => ({ id: "ASV" + String(r + 1).padStart(3, "0"), seq: centroids[i].seq, counts: table[i] }));
    asvs = asvs.filter((a) => a.counts.some((x) => x > 0));
    per.forEach((p, j) => { p.track.inASVs = asvs.reduce((s, a) => s + a.counts[j], 0); });

    await step("taxonomy", "Naming the organisms");
    const ref = input.reference ? buildReference(input.reference) : null;
    for (let i = 0; i < asvs.length; i++) {
      if (i % 50 === 0) await yieldFn();
      const c = ref ? classify(asvs[i].seq, ref) : { lin: ["", "", "", "", "", "", ""], identity: 0 };
      asvs[i].lin = c.lin; asvs[i].identity = c.identity;
    }

    await step("contam", "Screening for contamination");
    const types = input.samples.map((s) => s.type);
    const negIdx = types.map((t, j) => (t === "negative" ? j : -1)).filter((j) => j >= 0);
    const smpIdx = types.map((t, j) => (t === "sample" ? j : -1)).filter((j) => j >= 0);
    for (const a of asvs) {
      const pn = negIdx.length ? negIdx.filter((j) => a.counts[j] > 0).length / negIdx.length : 0;
      const ps = smpIdx.length ? smpIdx.filter((j) => a.counts[j] > 0).length / smpIdx.length : 0;
      a.prevNeg = pn; a.prevSmp = ps;
      a.contaminant = negIdx.length > 0 && pn > 0 && pn > ps;
    }

    await step("diversity", "Measuring diversity");
    const keepAsv = asvs.filter((a) => !(opts.removeContaminants && a.contaminant));
    const depths = smpIdx.map((j) => keepAsv.reduce((s, a) => s + a.counts[j], 0));
    const usable = smpIdx.filter((j, k) => depths[k] > 0);
    const depth = usable.length ? Math.min(...usable.map((j) => keepAsv.reduce((s, a) => s + a.counts[j], 0))) : 0;
    const rng = mulberry32(12345);
    const rare = {};
    for (const j of usable) rare[j] = rarefy(keepAsv.map((a) => a.counts[j]), depth, rng);
    const alpha = usable.map((j) => ({ sample: j, observed: rare[j].filter((x) => x > 0).length, shannon: shannon(rare[j]) }));
    let beta = null;
    if (usable.length >= 3) {
      const D = usable.map((a) => usable.map((b) => brayCurtis(rare[a], rare[b])));
      beta = { samples: usable, D, ...pcoa(D) };
    }

    return {
      asvs, track: per.map((p) => p.track), depth, alpha, beta, chimeras: nChim,
      contaminants: asvs.filter((a) => a.contaminant).length,
      removedContaminants: !!opts.removeContaminants,
      hasReference: !!ref,
    };
  }

  const api = { parseFastq, parseFasta, revcomp, findPrimer, mergePair, expectedErrors, processSample,
                denoise, clusterGreedy, flagChimeras, bandedEdit, kmerCodes, SeqIndex, parseLineage, buildReference, classify, rarefy, shannon, brayCurtis,
                pcoa, run, RANKS, chooseTruncation, editDistance, jcDistance, neighborJoining, midpointRoot, buildTree, newick, faithPD, unifrac };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.AFE = api;
})(typeof window !== "undefined" ? window : globalThis);
