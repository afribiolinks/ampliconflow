/* kaiju16s — Kaiju-style read classification for 16S rRNA, in the browser or Node.
 *
 * Kaiju (Menzel, Ng & Krogh 2016, Nat Commun 7:11257) classifies every read on its
 * own: it searches maximum exact matches (MEMs) in an FM-index of a reference
 * database, optionally extends them allowing mismatches ("Greedy" mode), and assigns
 * the read to the lowest common ancestor (LCA) of the reference sequences with the
 * best score. Kaiju does this on proteins (six-frame translation); 16S rRNA is not
 * protein-coding, so here the same model runs on nucleotides:
 *
 *   1. MEM search     backward search in an FM-index (BWT + occurrence counts +
 *                     sampled suffix array) of NCBI RefSeq 16S, both read strands
 *   2. extension      the best-matching references are aligned to the read
 *                     (mismatches and small gaps allowed) to score identity
 *   3. LCA            the read gets the LCA of all references within 0.2 % of the
 *                     best identity, cut back to the deepest rank that identity
 *                     supports (species 98.7 %, genus 94.5 %, family 86.5 %,
 *                     order 82.0 %, class 78.5 %, phylum 75.0 %; Yarza et al. 2014)
 */
(function (root) {
  "use strict";

  const CODE = new Int8Array(256).fill(-1);
  CODE[65] = 0; CODE[67] = 1; CODE[71] = 2; CODE[84] = 3;      // A C G T
  CODE[97] = 0; CODE[99] = 1; CODE[103] = 2; CODE[116] = 3;
  const BASES = "ACGT";
  const RANK_MIN_ID = [0.0, 0.75, 0.785, 0.82, 0.865, 0.945, 0.995];   // domain..species (species stricter than 98.7 %: see README)
  const RANK_NAMES = ["domain", "phylum", "class", "order", "family", "genus", "species"];

  function popcount(x) {
    x = x - ((x >>> 1) & 0x55555555);
    x = (x & 0x33333333) + ((x >>> 2) & 0x33333333);
    return (((x + (x >>> 4)) & 0x0f0f0f0f) * 0x01010101) >>> 24;
  }
  const PAT = [0x00000000, 0x55555555, 0xaaaaaaaa, 0xffffffff];
  // bit 0 of each 2-bit slot set where the symbol equals c
  function matchBits(word, c) { const x = (word ^ PAT[c]) >>> 0; return ~(x | (x >>> 1)) & 0x55555555; }

  // ------------------------------------------------------------------- FM-index
  class FMIndex {
    constructor(m) {
      this.n = m.n; this.C = m.C; this.saRate = m.saRate;
      this.bwt = m.bwt;                       // Uint32Array, 16 symbols per word
      this.samples = m.samples;               // Int32Array, SA of rows 0, rate, 2·rate, …
      this.dollarRows = m.dollarRows;         // sorted rows whose BWT symbol is '$'
      this.dollarSA = m.dollarSA;
      const nWords = this.bwt.length, nBlocks = (nWords >>> 2) + 1;
      // occurrence counts at every 64th row ('$' rows are packed as A; corrected below)
      const occ = new Int32Array(nBlocks * 4);
      const cnt = [0, 0, 0, 0];
      for (let w = 0; w < nWords; w++) {
        if ((w & 3) === 0) { const b = (w >>> 2) * 4; occ[b] = cnt[0]; occ[b + 1] = cnt[1]; occ[b + 2] = cnt[2]; occ[b + 3] = cnt[3]; }
        const x = this.bwt[w];
        for (let c = 0; c < 4; c++) cnt[c] += popcount(matchBits(x, c));
      }
      if ((nWords & 3) === 0) { const b = (nWords >>> 2) * 4; occ[b] = cnt[0]; occ[b + 1] = cnt[1]; occ[b + 2] = cnt[2]; occ[b + 3] = cnt[3]; }
      this.occ = occ;
      // '$' rows as a bit vector with rank support
      const dw = (this.n >>> 5) + 1;
      this.dbits = new Uint32Array(dw);
      for (const r of this.dollarRows) this.dbits[r >>> 5] |= 1 << (r & 31);
      this.dcum = new Int32Array(dw + 1);
      for (let i = 0; i < dw; i++) this.dcum[i + 1] = this.dcum[i] + popcount(this.dbits[i]);
    }
    isDollar(row) { return (this.dbits[row >>> 5] >>> (row & 31)) & 1; }
    dollarRank(i) { const w = i >>> 5, b = i & 31; return this.dcum[w] + (b ? popcount(this.dbits[w] & ((1 << b) - 1)) : 0); }
    // number of symbol c in BWT[0, i)
    rank(c, i) {
      const bw = i >>> 4, blk = i >>> 6;
      let r = this.occ[blk * 4 + c];
      for (let w = blk * 4; w < bw; w++) r += popcount(matchBits(this.bwt[w], c));
      const rem = i & 15;
      if (rem) r += popcount(matchBits(this.bwt[bw], c) & ((1 << (2 * rem)) - 1));
      if (c === 0) r -= this.dollarRank(i);
      return r;
    }
    symbol(row) { return this.isDollar(row) ? -1 : (this.bwt[row >>> 4] >>> ((row & 15) * 2)) & 3; }
    LF(row) { const c = this.symbol(row); return this.C[c] + this.rank(c, row); }
    dollarIndex(row) {
      let lo = 0, hi = this.dollarRows.length - 1;
      while (lo < hi) { const mid = (lo + hi) >> 1; if (this.dollarRows[mid] < row) lo = mid + 1; else hi = mid; }
      return lo;
    }
    // text position of the suffix at `row`
    locate(row) {
      let steps = 0;
      while (row % this.saRate !== 0) {
        if (this.isDollar(row)) return this.dollarSA[this.dollarIndex(row)] + steps;
        row = this.LF(row); steps++;
      }
      return this.samples[row / this.saRate] + steps;
    }
  }

  // ------------------------------------------------------------- reference db
  class RefDB {
    constructor(fm, meta) {
      this.fm = fm; this.meta = meta;
      this.start = Int32Array.from(meta.start);
      this.cache = new Map();
    }
    refOf(pos) {                       // reference whose span contains text position pos
      let lo = 0, hi = this.start.length - 1;
      while (lo < hi) { const mid = (lo + hi + 1) >> 1; if (this.start[mid] <= pos) lo = mid; else hi = mid - 1; }
      return lo;
    }
    // reference sequence, rebuilt from the FM-index by walking LF backwards from its '$'
    seq(r) {
      let s = this.cache.get(r);
      if (s) return s;
      const L = this.meta.len[r], out = new Array(L);
      let row = this.meta.endRow[r];
      for (let k = L - 1; k >= 0; k--) { const c = this.fm.symbol(row); out[k] = BASES[c]; row = this.fm.C[c] + this.fm.rank(c, row); }
      s = out.join("");
      if (this.cache.size > 4000) this.cache.delete(this.cache.keys().next().value);
      this.cache.set(r, s);
      return s;
    }
    lineage(r) { return this.meta.lineages[this.meta.lin[r]]; }
  }

  // ------------------------------------------------------------------- helpers
  function revcomp(s) {
    const m = { A: "T", C: "G", G: "C", T: "A" };
    let o = "";
    for (let i = s.length - 1; i >= 0; i--) o += m[s[i]] || "N";
    return o;
  }

  // Banded semi-global edit distance: the whole query must align, the reference
  // may have free leading/trailing overhang. diag = where query[0] sits in ref.
  function alignBanded(q, ref, diag, band, maxEd) {
    const m = q.length, W = 2 * band + 1, INF = 1 << 29;
    if (!alignBanded.buf || alignBanded.buf[0].length < W + 2) alignBanded.buf = [new Int32Array(W + 2), new Int32Array(W + 2)];
    let prev = alignBanded.buf[0], cur = alignBanded.buf[1];
    // cell k in row i is reference column j = i + diag - band + k
    for (let k = 0; k < W; k++) { const j = diag - band + k; prev[k] = j >= 0 && j <= ref.length ? 0 : INF; }
    for (let i = 1; i <= m; i++) {
      const qc = q.charCodeAt(i - 1);
      let rowMin = INF;
      for (let k = 0; k < W; k++) {
        const j = i + diag - band + k;
        if (j < 0 || j > ref.length) { cur[k] = INF; continue; }
        let v = INF;
        // match / mismatch: previous row, column j-1 → same index k (columns shift with rows)
        if (j >= 1) v = prev[k] + (qc === ref.charCodeAt(j - 1) ? 0 : 1);
        // extra base in the read: previous row, same column j → index k+1
        if (k + 1 < W && prev[k + 1] + 1 < v) v = prev[k + 1] + 1;
        // base missing from the read: same row, column j-1 → index k-1
        if (k > 0 && cur[k - 1] + 1 < v) v = cur[k - 1] + 1;
        cur[k] = v;
        if (v < rowMin) rowMin = v;
      }
      if (rowMin > maxEd) return INF;
      const t = prev; prev = cur; cur = t;
    }
    let best = INF;
    for (let k = 0; k < W; k++) if (prev[k] < best) best = prev[k];
    return best;
  }

  // ------------------------------------------------------------------ classifier
  class Classifier {
    constructor(db, opts) {
      this.db = db; this.fm = db.fm;
      // rankMinId: identity needed per rank (default 16S values); requireAlignment: no MEM-only calls (shotgun screening)
      this.o = Object.assign({ minMem: 40, step: 8, maxLocate: 64, maxCand: 12, band: 24, minId: 0.75, tie: 0.002,
                               memKeep: 0.6, memMax: 12, rankMinId: RANK_MIN_ID, requireAlignment: false, tieBases: 0 }, opts || {});
    }

    // Kaiju MEM search: longest exact matches ending at every `step`-th read position,
    // pruned once no remaining position can beat the best; returns the best few.
    mems(seq) {
      const fm = this.fm, n = fm.n, step = this.o.step;
      const hits = [];
      let bestLen = 0;
      for (let j = seq.length - 1; j >= 0; j -= step) {
        if (j + 1 < bestLen * this.o.memKeep) break;
        let lo = 0, hi = n, len = 0, k = j;
        while (k >= 0) {
          const c = CODE[seq.charCodeAt(k)];
          if (c < 0) break;
          const nlo = fm.C[c] + fm.rank(c, lo), nhi = fm.C[c] + fm.rank(c, hi);
          if (nlo >= nhi) break;
          lo = nlo; hi = nhi; len++; k--;
        }
        if (len >= this.o.minMem) {
          hits.push({ len, lo, hi, qStart: k + 1 });
          if (len > bestLen) bestLen = len;
        }
      }
      hits.sort((a, b) => b.len - a.len);
      return hits.filter((h) => h.len >= bestLen * this.o.memKeep).slice(0, this.o.memMax);
    }

    classify(read) {
      const fwd = read.toUpperCase();
      const strands = [fwd, revcomp(fwd)];
      let mem = [], strand = 0, bestLen = 0;
      strands.forEach((s, si) => {
        const h = this.mems(s);
        if (h.length && h[0].len > bestLen) { bestLen = h[0].len; mem = h; strand = si; }
      });
      if (!mem.length) return { classified: false, memLen: bestLen };
      const q = strands[strand];

      // candidate references from the best MEMs, with their diagonal (read start in ref)
      const cand = new Map();
      for (const h of mem) {
        const span = h.hi - h.lo, stepRow = Math.max(1, Math.floor(span / this.o.maxLocate));
        for (let row = h.lo; row < h.hi; row += stepRow) {
          const pos = this.fm.locate(row);
          const r = this.db.refOf(pos);
          if (this.exclude && this.exclude(r)) continue;          // test hook: pretend r is not in the database
          const diag = pos - this.db.start[r] - h.qStart;
          const c = cand.get(r);
          if (!c || h.len > c.len) cand.set(r, { r, diag, len: h.len });
        }
      }
      const ranked = [...cand.values()].sort((a, b) => b.len - a.len);
      const top = ranked.slice(0, this.o.maxCand);

      // Greedy-style extension: identity of the read to each candidate over their overlap
      let bestId = -1;
      const scored = [];
      for (const c of top) {
        const ref = this.db.seq(c.r);
        const qs = Math.max(0, -c.diag), qe = Math.min(q.length, ref.length - c.diag);
        const ov = qe - qs;
        if (ov < Math.min(q.length, 0.7 * ref.length, 0.7 * q.length) || ov < 60) continue;
        const sub = q.slice(qs, qe);
        const maxEd = Math.floor(ov * (1 - this.o.minId));
        const ed = alignBanded(sub, ref, c.diag + qs, this.o.band, maxEd);
        if (ed > maxEd) continue;
        const id = 1 - ed / ov;
        scored.push({ r: c.r, id });
        if (id > bestId) bestId = id;
      }
      if (!scored.length) {
        if (this.o.requireAlignment) return { classified: false, memLen: bestLen };
        // no alignment passed: fall back to Kaiju MEM mode (LCA of the longest-match references)
        const lin = this.lca(ranked.filter((c) => c.len === ranked[0].len).map((c) => c.r));
        const cut = lin.slice(0, 2);                 // exact matches alone: report domain/phylum only
        return { classified: !!cut[0], lineage: cut.concat(["", "", "", "", ""]), identity: null, memLen: bestLen, refs: [], mode: "mem" };
      }
      // ties: references within `tie` of the best identity; for short reads (tieBases) at least that many
      // differences, since one sequencing error moves a 150-base read by 0.7 % (shotgun fragments)
      const tie = Math.max(this.o.tie, this.o.tieBases ? this.o.tieBases / q.length : 0);
      const best = scored.filter((s) => s.id >= bestId - tie).map((s) => s.r);
      let lin = this.lca(best);
      // cut back to the deepest rank the identity supports
      const cut = this.o.rankMinId;
      lin = lin.map((v, i) => (bestId >= cut[i] ? v : ""));
      for (let i = 0; i < lin.length; i++) if (!lin[i]) { for (let k = i; k < lin.length; k++) lin[k] = ""; break; }
      // genus-ambiguous read (identity good enough for a genus, but the tied references span several
      // genera): list those genera (lineage down to genus) for abundance re-estimation, as Bracken does
      let genera = null;
      if (lin[0] && !lin[5] && bestId >= cut[5]) {
        const seen = new Map();
        for (const r of best) { const l = this.db.lineage(r); if (l[5] && !seen.has(l[5]) && seen.size < 24) seen.set(l[5], l.slice(0, 6)); }
        if (seen.size > 1) genera = [...seen.values()];
      }
      return { classified: !!lin[0], lineage: lin, identity: bestId, memLen: bestLen, refs: best.map((r) => this.db.meta.acc[r]), refIdx: best, mode: "greedy", genera };
    }

    lca(refs) {
      const out = ["", "", "", "", "", "", ""];
      if (!refs.length) return out;
      const lins = refs.map((r) => this.db.lineage(r));
      for (let i = 0; i < 7; i++) {
        const v = lins[0][i];
        if (!v || lins.some((l) => l[i] !== v)) break;
        out[i] = v;
      }
      return out;
    }
  }


  // ------------------------------------------------------------------- Kraken 2-style k-mer LCA
  // Wood, Lu & Langmead 2019. Every k-mer (k = 31) of the read is looked up exactly; its taxon is the
  // lowest common ancestor (LCA) of the references containing it (from up to `sample` matching
  // references, spread evenly over the match interval, and cached). The read goes to the taxon with the
  // highest-scoring root-to-leaf path (sum of the k-mer hits on the path); --confidence and
  // --minimum-hit-groups work as in Kraken 2. Reads over 500 bases use every 4th k-mer (Kraken 2 also
  // samples k-mers, through minimizers).
  class KmerLCA {
    constructor(db, opts) {
      this.db = db; this.fm = db.fm;
      this.o = Object.assign({ k: 31, sample: 48, confidence: 0, minHits: 2, longStep: 4 }, opts || {});
      this.cache = new Map();
      this.keyOf = new Map([["", 0]]); this.lin = [[]]; this.parent = [-1]; this.depth = [0];
    }
    node(L, d) {                                  // intern the lineage prefix L[0..d)
      let id = 0, key = "";
      for (let i = 0; i < d; i++) {
        key += (i ? "|" : "") + L[i];
        let n = this.keyOf.get(key);
        if (n === undefined) { n = this.lin.length; this.keyOf.set(key, n); this.lin.push(L.slice(0, i + 1)); this.parent.push(id); this.depth.push(i + 1); }
        id = n;
      }
      return id;
    }
    kmerTaxon(lo, hi) {
      const key = lo * 67108864 + (hi - lo);
      let v = this.cache.get(key);
      if (v !== undefined) return v;
      const span = hi - lo, take = Math.min(span, this.o.sample);
      let L0 = null, d = 7;
      for (let t = 0; t < take; t++) {
        const row = lo + Math.floor(t * span / take);
        const L = this.db.lineage(this.db.refOf(this.fm.locate(row)));
        if (!L0) { L0 = L; d = 0; while (d < 7 && L[d]) d++; continue; }
        for (let i = 0; i < d; i++) if (L[i] !== L0[i]) { d = i; break; }
        if (!d) break;
      }
      v = this.node(L0, d);
      if (this.cache.size > 2000000) this.cache.clear();
      this.cache.set(key, v);
      return v;
    }
    interval(s, i, k) {
      const fm = this.fm; let lo = 0, hi = fm.n;
      for (let j = i + k - 1; j >= i; j--) {
        const c = CODE[s.charCodeAt(j)]; if (c < 0) return null;
        lo = fm.C[c] + fm.rank(c, lo); hi = fm.C[c] + fm.rank(c, hi);
        if (lo >= hi) return false;
      }
      return [lo, hi];
    }
    isAncestor(a, b) { while (b > 0 && this.depth[b] > this.depth[a]) b = this.parent[b]; return a === b; }
    classify(read) {
      const k = this.o.k, fwd = read.toUpperCase();
      if (fwd.length < k) return { classified: false, kmers: 0, hits: 0 };
      // orientation: probe a few k-mers on each strand
      const rc = revcomp(fwd), probes = 6;
      let pf = 0, pr = 0;
      for (let t = 0; t < probes; t++) { const i = Math.floor(t * (fwd.length - k) / Math.max(1, probes - 1)); if (this.interval(fwd, i, k)) pf++; if (this.interval(rc, i, k)) pr++; }
      const s = pr > pf ? rc : fwd, step = s.length > 500 ? this.o.longStep : 1;
      const counts = new Map(); let total = 0, hits = 0;
      for (let i = 0; i + k <= s.length; i += step) {
        const iv = this.interval(s, i, k);
        if (iv === null) continue;                  // ambiguous base: not counted (as Kraken 2)
        total++;
        if (!iv) continue;
        const t = this.kmerTaxon(iv[0], iv[1]);
        counts.set(t, (counts.get(t) || 0) + 1); hits++;
      }
      if (hits < this.o.minHits) return { classified: false, kmers: total, hits };
      // highest-weighted root-to-leaf path
      let best = [], bestScore = -1;
      for (const t of counts.keys()) {
        let sc = 0; for (let a = t; a >= 0; a = this.parent[a]) sc += counts.get(a) || 0;
        if (sc > bestScore) { bestScore = sc; best = [t]; } else if (sc === bestScore) best.push(t);
      }
      let call = best[0];
      for (const t of best.slice(1)) { let a = call; while (!this.isAncestor(a, t)) a = this.parent[a]; call = a; }
      // confidence: k-mers in the clade of the call / all k-mers; move up until it is reached
      const clade = (n) => { let c = 0; for (const [t, v] of counts) if (this.isAncestor(n, t)) c += v; return c; };
      let conf = clade(call) / total;
      while (call > 0 && conf < this.o.confidence) { call = this.parent[call]; conf = clade(call) / total; }
      const lin = this.lin[call].concat(["", "", "", "", "", "", ""]).slice(0, 7);
      return { classified: call > 0, lineage: lin, identity: null, kmers: total, hits, confidence: conf, node: call, refs: [] };
    }
  }

  // Bracken (Lu et al. 2017): re-estimate reads per taxon at one rank. Reads that Kraken left at a
  // higher node X go to the taxa T below X in proportion to P(X | T) x reads assigned to T, where
  // P(X | T) is how often reads of T's references are left at X (computed beforehand, per read length).
  // Taxa with fewer than `threshold` reads are dropped, as in Bracken (-t, default 10).
  function bracken(lineages, level, distrib, threshold = 10) {
    // lineages: assigned lineage per classified read (arrays of 7)
    const key = (L, d) => L.slice(0, d).join("|");
    const direct = new Map(), above = new Map();
    for (const L of lineages) {
      let d = 0; while (d < 7 && L[d]) d++;
      if (d > level) { const kk = key(L, level + 1); direct.set(kk, (direct.get(kk) || 0) + 1); }
      else if (d > 0) { const kk = key(L, d); above.set(kk, (above.get(kk) || 0) + 1); }
    }
    const keep = new Map([...direct].filter(([, n]) => n >= threshold));
    const added = new Map([...keep.keys()].map((t) => [t, 0]));
    let unplaced = 0;
    for (const [X, n] of above) {
      const cand = [...keep.keys()].filter((t) => t.startsWith(X + "|"));
      const w = cand.map((t) => ((distrib && distrib[t] && distrib[t][X]) || 0) * keep.get(t));
      const tot = w.reduce((a, b) => a + b, 0);
      if (!tot) { unplaced += n; continue; }
      cand.forEach((t, i) => added.set(t, added.get(t) + n * w[i] / tot));
    }
    const rows = [...keep].map(([t, n]) => ({ taxon: t.split("|").pop(), lineage: t, kraken: n, added: added.get(t), est: n + added.get(t) }));
    const sum = rows.reduce((a, r) => a + r.est, 0);
    rows.forEach((r) => { r.fraction = sum ? r.est / sum : 0; });
    rows.sort((a, b) => b.est - a.est);
    return { rows, unplaced, dropped: [...direct].filter(([, n]) => n < threshold).reduce((a, [, n]) => a + n, 0) };
  }

  // ------------------------------------------------------------------- naive Bayes (RDP classifier)
  // Wang et al. 2007, as used by DADA2 assignTaxonomy (and QIIME 2's naive Bayes classifiers): 8-base
  // words, P(w|g) = (m(w,g) + P_w) / (M_g + 1) with P_w = (n(w) + 0.5) / (N + 1); classes = genera
  // (or the deepest named rank); 100 bootstraps on 1/8 of the words give a confidence per rank.
  // Species are added only for an exact match to references of one species (as DADA2 addSpecies).
  class NaiveBayes {
    constructor(db, opts) {
      this.db = db; this.o = Object.assign({ k: 8, boots: 100, minBoot: 80, seed: 100 }, opts || {});
      const W = 1 << (2 * this.o.k), nRef = db.meta.acc.length;
      const classOf = new Map(); this.classLin = []; this.classSize = [];
      const refClass = new Int32Array(nRef);
      for (let r = 0; r < nRef; r++) {
        const L = db.lineage(r); let d = 0; while (d < 6 && L[d]) d++;      // up to genus
        const key = L.slice(0, d).join("|");
        let c = classOf.get(key); if (c === undefined) { c = this.classLin.length; classOf.set(key, c); this.classLin.push(L.slice(0, d)); this.classSize.push(0); }
        refClass[r] = c; this.classSize[c]++;
      }
      // word -> (class, number of the class's references containing it), stored compactly (CSR):
      // pass 1 counts the classes per word, pass 2 fills them in; then the scoring terms are precomputed
      const W1 = W, order = [...Array(nRef).keys()].sort((a, b) => refClass[a] - refClass[b]);
      // opts.trim(seq): train on the amplified region only (as QIIME 2 feature-classifier extract-reads);
      // references where the region is not found are kept whole
      let trimmed = 0;
      const seqs = order.map((r) => { const s = db.seq(r); if (!this.o.trim) return s; const x = this.o.trim(s); if (x) { trimmed++; return x; } return s; });
      this.trimmed = trimmed;
      const nw = new Uint32Array(W1), deg = new Uint32Array(W1), seenR = new Int32Array(W1).fill(-1), seenC = new Int32Array(W1).fill(-1);
      const scan = (fn) => order.forEach((r, oi) => {
        const s = seqs[oi], cur = refClass[r]; let code = 0, valid = 0;
        for (let i = 0; i < s.length; i++) {
          const c = CODE[s.charCodeAt(i)]; if (c < 0) { valid = 0; continue; }
          code = ((code << 2) | c) & (W1 - 1); if (++valid < this.o.k) continue;
          if (seenR[code] !== r) { seenR[code] = r; fn(code, cur); }
        }
      });
      scan((w, cur) => { nw[w]++; if (seenC[w] !== cur) { seenC[w] = cur; deg[w]++; } });
      const off = new Uint32Array(W1 + 1); for (let w = 0; w < W1; w++) off[w + 1] = off[w] + deg[w];
      const E = off[W1], cls = new Uint16Array(E), cnt = new Uint32Array(E), fill = off.slice(0, W1), last = new Uint32Array(W1);
      seenR.fill(-1); seenC.fill(-1);
      scan((w, cur) => { if (seenC[w] !== cur) { seenC[w] = cur; last[w] = fill[w]++; cls[last[w]] = cur; } cnt[last[w]]++; });
      this.W = W; this.N = nRef; this.nClass = this.classLin.length; this.entries = E;
      this.logPw = new Float64Array(W);
      for (let w = 0; w < W; w++) this.logPw[w] = Math.log((nw[w] + 0.5) / (nRef + 1));
      this.off = off; this.cls = cls; this.gain = new Float32Array(E);
      for (let w = 0; w < W; w++) { const Pw = Math.exp(this.logPw[w]); for (let e = off[w]; e < off[w + 1]; e++) this.gain[e] = Math.log(cnt[e] + Pw) - this.logPw[w]; }
      this.logM1 = Float64Array.from(this.classSize, (m) => Math.log(m + 1));
    }
    words(s) {
      const W = this.W, k = this.o.k, out = []; let code = 0, valid = 0;
      for (let i = 0; i < s.length; i++) { const c = CODE[s.charCodeAt(i)]; if (c < 0) { valid = 0; continue; } code = ((code << 2) | c) & (W - 1); if (++valid >= k) out.push(code); }
      return out;
    }
    best(ws, score) {
      score.fill(0);
      let base = 0; const off = this.off, cls = this.cls, gain = this.gain;
      for (const w of ws) { base += this.logPw[w]; for (let e = off[w], end = off[w + 1]; e < end; e++) score[cls[e]] += gain[e]; }
      let bi = 0, bs = -Infinity; const n = ws.length, lm = this.logM1;
      for (let c = 0; c < this.nClass; c++) { const v = score[c] - n * lm[c]; if (v > bs) { bs = v; bi = c; } }
      return { c: bi, s: bs + base };
    }
    classify(seq) {
      const fwd = seq.toUpperCase(), score = new Float64Array(this.nClass);
      const wf = this.words(fwd), wr = this.words(revcomp(fwd));
      const bf = this.best(wf, score), br = this.best(wr, score);
      const ws = br.s > bf.s ? wr : wf, top = br.s > bf.s ? br : bf, strand = br.s > bf.s ? revcomp(fwd) : fwd;
      const L = this.classLin[top.c];
      // bootstrap: 1/8 of the words, drawn with replacement
      let x = this.o.seed; const rnd = () => (x = (x * 48271) % 2147483647) / 2147483647;
      const agree = new Array(7).fill(0), n = Math.max(1, Math.floor(ws.length / 8));
      for (let b = 0; b < this.o.boots; b++) {
        const sub = new Array(n); for (let i = 0; i < n; i++) sub[i] = ws[Math.floor(rnd() * ws.length)];
        const B = this.classLin[this.best(sub, score).c];
        for (let i = 0; i < L.length; i++) { if (B[i] !== L[i]) break; agree[i]++; }
      }
      const boot = agree.map((a) => a / this.o.boots);
      const lin = ["", "", "", "", "", "", ""];
      for (let i = 0; i < L.length; i++) { if (100 * boot[i] < this.o.minBoot) break; lin[i] = L[i]; }
      // species: exact match to references of a single species within the assigned genus
      if (lin[5]) {
        const fm = this.db.fm; let lo = 0, hi = fm.n;
        for (let j = strand.length - 1; j >= 0 && lo < hi; j--) { const c = CODE[strand.charCodeAt(j)]; if (c < 0) { lo = hi; break; } lo = fm.C[c] + fm.rank(c, lo); hi = fm.C[c] + fm.rank(c, hi); }
        if (lo < hi && hi - lo <= 500) {
          const sp = new Set(); let sameGenus = true;
          for (let row = lo; row < hi; row++) { const R = this.db.lineage(this.db.refOf(fm.locate(row))); sp.add(R[6]); if (R[5] !== lin[5]) sameGenus = false; }
          if (sp.size === 1 && sameGenus && [...sp][0]) { lin[6] = [...sp][0]; boot[6] = 1; }
        }
      }
      return { classified: !!lin[0], lineage: lin, identity: null, boot, refs: [] };
    }
  }

  // ------------------------------------------------------------------- loading
  function b64ToBytes(s) {
    if (typeof Buffer !== "undefined") return new Uint8Array(Buffer.from(s, "base64"));
    const bin = atob(s), out = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
    return out;
  }
  async function gunzip(bytes) {
    if (typeof DecompressionStream !== "undefined") {
      const ds = new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip")));
      return new Uint8Array(await ds.arrayBuffer());
    }
    return new Uint8Array(require("zlib").gunzipSync(Buffer.from(bytes)));
  }
  // getText(name) -> Promise<string>; progress(fraction)
  async function loadDB(getText, progress) {
    const man = JSON.parse(await getText("manifest.json"));
    const parts = [...man.files.bwt, ...man.files.sa, man.dollar, man.refs];
    let done = 0;
    const fetchAll = async (names) => {
      const texts = await Promise.all(names.map(async (nm) => { const t = await getText(nm); done++; progress && progress(done / parts.length); return t; }));
      return texts.join("");
    };
    const [bwtB, saB, dB, refB] = await Promise.all([
      fetchAll(man.files.bwt).then((t) => gunzip(b64ToBytes(t))),
      fetchAll(man.files.sa).then((t) => gunzip(b64ToBytes(t))),
      fetchAll([man.dollar]).then((t) => gunzip(b64ToBytes(t))),
      fetchAll([man.refs]).then((t) => gunzip(b64ToBytes(t))),
    ]);
    const al = (b) => (b.byteOffset % 4 ? b.slice() : b);
    const bwt = new Uint32Array(al(bwtB).buffer, al(bwtB).byteOffset, bwtB.byteLength >>> 2);
    const samples = new Int32Array(al(saB).buffer, al(saB).byteOffset, saB.byteLength >>> 2);
    const pairs = new Int32Array(al(dB).buffer, al(dB).byteOffset, dB.byteLength >>> 2);
    const nd = pairs.length >>> 1, dollarRows = new Int32Array(nd), dollarSA = new Int32Array(nd);
    for (let i = 0; i < nd; i++) { dollarRows[i] = pairs[2 * i]; dollarSA[i] = pairs[2 * i + 1]; }
    const meta = JSON.parse(new TextDecoder().decode(refB));
    const fm = new FMIndex({ n: man.n, C: man.C, saRate: man.saRate, bwt, samples, dollarRows, dollarSA });
    return { db: new RefDB(fm, meta), manifest: man };
  }

  const api = { FMIndex, RefDB, Classifier, KmerLCA, NaiveBayes, bracken, loadDB, alignBanded, revcomp, RANK_NAMES, RANK_MIN_ID };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.K16 = api;
})(typeof window !== "undefined" ? window : globalThis);
