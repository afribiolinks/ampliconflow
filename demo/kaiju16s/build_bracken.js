#!/usr/bin/env node
/* Bracken expected-classification tables for the Kraken-style method (like bracken-build).
 *
 *   node build_bracken.js <kaiju16s.js> <index-dir> [lengths=150,250,300,450,full] [threads]
 *
 * Every reference is cut into reads of each length (step = length; "full" = the whole reference) and
 * classified with the k-mer LCA method. For each taxon T at each rank (phylum..genus) we record P(X | T):
 * the fraction of T's reads left at each higher node X. Bracken uses these to give reads left at X back
 * to the taxa below it. Written to <index-dir>/bracken.json.gz.txt (gzip + base64 text, like the index).
 */
"use strict";
const { Worker, isMainThread, parentPort, workerData } = require("worker_threads");
const fs = require("fs"), path = require("path"), zlib = require("zlib"), os = require("os");

if (isMainThread) {
  const [kpath, dir] = process.argv.slice(2);
  const lengths = (process.argv[4] || "150,250,300,450,full").split(",");
  const threads = Number(process.argv[5]) || Math.max(1, os.cpus().length);
  const nRef = JSON.parse(zlib.gunzipSync(Buffer.from(fs.readFileSync(path.join(dir, "refs.json.gz.txt"), "utf8"), "base64"))).acc.length;
  const t0 = Date.now(); let done = 0;
  const parts = [];
  for (let w = 0; w < threads; w++) parts.push(new Promise((resolve, reject) => {
    const wk = new Worker(__filename, { workerData: { kpath: path.resolve(kpath), dir, lengths, from: Math.floor(w * nRef / threads), to: Math.floor((w + 1) * nRef / threads) } });
    wk.on("message", (m) => { if (m.progress) { done += m.progress; if (done % 2000 < m.progress) console.error("  " + done + " / " + nRef + " references, " + ((Date.now() - t0) / 1000).toFixed(0) + " s"); } else resolve(m); });
    wk.on("error", reject);
  }));
  Promise.all(parts).then((res) => {
    // merge counts: counts[len][level][T][X] and totals[len][level][T]
    const out = { method: "k-mer LCA, k=31", lengths, levels: [1, 2, 3, 4, 5], distrib: {} };
    for (const L of lengths) {
      out.distrib[L] = {};
      for (const lvl of out.levels) {
        const cnt = {}, tot = {};
        for (const r of res) {
          for (const [T, n] of Object.entries(r.tot[L][lvl])) tot[T] = (tot[T] || 0) + n;
          for (const [T, xs] of Object.entries(r.cnt[L][lvl])) { const c = cnt[T] || (cnt[T] = {}); for (const [X, n] of Object.entries(xs)) c[X] = (c[X] || 0) + n; }
        }
        const d = {};
        for (const [T, xs] of Object.entries(cnt)) { const e = {}; for (const [X, n] of Object.entries(xs)) { const f = n / tot[T]; if (f >= 0.001) e[X] = +f.toFixed(4); } if (Object.keys(e).length) d[T] = e; }
        out.distrib[L][lvl] = d;
      }
    }
    const txt = zlib.gzipSync(Buffer.from(JSON.stringify(out)), { level: 9 }).toString("base64");
    fs.writeFileSync(path.join(dir, "bracken.json.gz.txt"), txt);
    const man = JSON.parse(fs.readFileSync(path.join(dir, "manifest.json"), "utf8"));
    man.bracken = { file: "bracken.json.gz.txt", lengths, method: out.method };
    fs.writeFileSync(path.join(dir, "manifest.json"), JSON.stringify(man, null, 1));
    console.log("wrote", path.join(dir, "bracken.json.gz.txt"), (txt.length / 1e6).toFixed(2), "MB in", ((Date.now() - t0) / 1000).toFixed(0), "s");
  });
} else {
  (async () => {
    const K = require(workerData.kpath);
    const { db } = await K.loadDB(async (n) => fs.readFileSync(path.join(workerData.dir, n), "utf8"));
    const C = new K.KmerLCA(db);
    const cnt = {}, tot = {};
    for (const L of workerData.lengths) { cnt[L] = {}; tot[L] = {}; for (const lvl of [1, 2, 3, 4, 5]) { cnt[L][lvl] = {}; tot[L][lvl] = {}; } }
    let since = 0;
    for (let r = workerData.from; r < workerData.to; r++) {
      const T = db.lineage(r), s = db.seq(r);
      let depthT = 0; while (depthT < 7 && T[depthT]) depthT++;
      for (const L of workerData.lengths) {
        const len = L === "full" ? s.length : Number(L);
        if (s.length < len) continue;
        for (let st = 0; st + len <= s.length; st += len) {
          const o = C.classify(s.slice(st, st + len));
          let d = 0; if (o.classified) while (d < 7 && o.lineage[d]) d++;
          for (const lvl of [1, 2, 3, 4, 5]) {
            if (depthT <= lvl) continue;                       // reference not named to this rank
            const tk = T.slice(0, lvl + 1).join("|");
            tot[L][lvl][tk] = (tot[L][lvl][tk] || 0) + 1;
            if (d > 0 && d <= lvl) {                            // left above this rank: at node X (an ancestor or a wrong branch)
              const X = o.lineage.slice(0, d).join("|"), c = cnt[L][lvl][tk] || (cnt[L][lvl][tk] = {});
              c[X] = (c[X] || 0) + 1;
            }
          }
        }
      }
      if (++since === 250) { parentPort.postMessage({ progress: since }); since = 0; }
    }
    parentPort.postMessage({ cnt, tot });
  })();
}
