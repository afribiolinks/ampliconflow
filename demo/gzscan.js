/* gzscan.js — find the member boundaries of a multi-member gzip file without decompressing it.
 *
 * Browsers' DecompressionStream("gzip") stops at the end of the first gzip member ("Junk found after
 * end of compressed data"), but many FASTQ.gz files are several gzip members joined together (files
 * concatenated with cat, some sequencer and pipeline outputs). This walks the DEFLATE structure of each
 * member (block headers and Huffman symbols, nothing is written out) to find where it ends, so that each
 * member can be decoded by the browser's own decoder.
 *
 *   gzMembers(blob, onMember(start, end), onProgress(bytes)) -> Promise<number of members>
 * Works in a page, a Web Worker and Node (Blob). Memory: a 16 MB window of the compressed file.
 */
(function (root) {
  "use strict";
  const NEED = { need: true };
  const ORDER = [16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15];
  const LEXT = [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0];
  const DEXT = [0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13];

  // Huffman tree: 9-bit lookup table for short codes, canonical (count/symbol) decoding for longer ones
  function tree(lens, n) {
    const counts = new Uint16Array(16), offs = new Uint16Array(16), syms = new Uint16Array(n);
    for (let i = 0; i < n; i++) counts[lens[i]]++;
    counts[0] = 0;
    for (let i = 1; i < 16; i++) offs[i] = offs[i - 1] + counts[i - 1];
    for (let i = 0; i < n; i++) if (lens[i]) syms[offs[lens[i]]++] = i;
    const fast = new Int32Array(512);
    let code = 0; const next = new Uint16Array(16);
    for (let b = 1; b < 16; b++) { code = (code + counts[b - 1]) << 1; next[b] = code; }
    for (let i = 0; i < n; i++) {
      const l = lens[i]; if (!l) continue;
      const c = next[l]++; if (l > 9) continue;
      let r = 0; for (let k = 0; k < l; k++) r |= ((c >> k) & 1) << (l - 1 - k);
      for (let k = r; k < 512; k += 1 << l) fast[k] = (i << 4) | l;
    }
    return { counts, syms, fast };
  }
  const FIXED_L = (() => { const l = new Uint8Array(288); for (let i = 0; i < 288; i++) l[i] = i < 144 ? 8 : i < 256 ? 9 : i < 280 ? 7 : 8; return tree(l, 288); })();
  const FIXED_D = (() => { const l = new Uint8Array(30).fill(5); return tree(l, 30); })();

  async function gzMembers(blob, onMember, onProgress) {
    const size = blob.size;
    let buf = new Uint8Array(0), base = 0, eof = false;
    const load = async (start, len) => {
      const end = Math.min(size, start + len);
      buf = new Uint8Array(await blob.slice(start, end).arrayBuffer()); base = start; eof = end >= size;
    };
    const ensure = async (start, len) => { if (start < base || (start + len > base + buf.length && !eof)) await load(start, Math.max(len, 16 << 20)); };
    let bp = 0;                                       // absolute bit position
    const bits = (n) => {                             // n <= 24
      const i = (bp >>> 3) - base;
      if (i + 4 > buf.length && !eof) throw NEED;
      if (i >= buf.length) throw new Error("ends in the middle of the compressed data (the file may be cut short)");
      const v = ((buf[i] | (buf[i + 1] << 8) | (buf[i + 2] << 16) | (buf[i + 3] << 24)) >>> (bp & 7)) & ((1 << n) - 1);
      bp += n; return v;
    };
    const sym = (t) => {
      const i = (bp >>> 3) - base;
      if (i + 4 > buf.length && !eof) throw NEED;
      const e = t.fast[((buf[i] | (buf[i + 1] << 8) | (buf[i + 2] << 16)) >>> (bp & 7)) & 511];
      if (e) { bp += e & 15; return e >> 4; }
      let code = 0, first = 0, index = 0;              // long code: canonical decoding bit by bit
      for (let len = 1; len < 16; len++) {
        code |= bits(1); const c = t.counts[len];
        if (code - first < c) return t.syms[index + code - first];
        index += c; first = (first + c) << 1; code <<= 1;
      }
      throw new Error("is not valid gzip data");
    };
    const block = () => {                             // returns true for the final block
      const final = bits(1), type = bits(2);
      if (type === 0) {
        bp = (bp + 7) & ~7; const len = bits(16); bits(16);
        bp += len * 8; if ((bp >>> 3) - base > buf.length) { if (!eof) throw NEED; throw new Error("ends in the middle of the compressed data"); }
        return final;
      }
      let lt = FIXED_L, dt = FIXED_D;
      if (type === 2) {
        const hlit = bits(5) + 257, hdist = bits(5) + 1, hclen = bits(4) + 4;
        const cl = new Uint8Array(19); for (let i = 0; i < hclen; i++) cl[ORDER[i]] = bits(3);
        const ct = tree(cl, 19), lens = new Uint8Array(hlit + hdist);
        for (let i = 0; i < hlit + hdist;) {
          const s = sym(ct);
          if (s < 16) lens[i++] = s;
          else if (s === 16) { const p = lens[i - 1], r = 3 + bits(2); for (let k = 0; k < r; k++) lens[i++] = p; }
          else if (s === 17) i += 3 + bits(3);
          else i += 11 + bits(7);
        }
        lt = tree(lens.subarray(0, hlit), hlit); dt = tree(lens.subarray(hlit), hdist);
      } else if (type !== 1) throw new Error("is not valid gzip data");
      for (;;) {
        const s = sym(lt);
        if (s < 256) continue;
        if (s === 256) return final;
        const le = LEXT[s - 257]; if (le) bp += le;
        const d = sym(dt), de = DEXT[d]; if (de) bp += de;
      }
    };
    let pos = 0, n = 0;
    while (pos < size) {
      await ensure(pos, 1 << 16);
      const h = buf.subarray(pos - base);
      if (h[0] !== 31 || h[1] !== 139) {
        if (h.every((x) => x === 0)) break;            // zero padding after the last member
        throw new Error("is not valid gzip data at byte " + pos);
      }
      const flg = h[3]; let o = 10;
      if (flg & 4) o += 2 + (h[o] | (h[o + 1] << 8));
      if (flg & 8) { while (h[o]) o++; o++; }
      if (flg & 16) { while (h[o]) o++; o++; }
      if (flg & 2) o += 2;
      bp = (pos + o) * 8;
      for (;;) {
        const start = bp;
        await ensure(start >>> 3, 4 << 20);
        let fin;
        try { fin = block(); }
        catch (e) { if (e !== NEED) throw e; bp = start; await load(start >>> 3, 64 << 20); fin = block(); }
        if (fin) break;
        if (onProgress) onProgress(bp >>> 3);
      }
      const end = ((bp + 7) >>> 3) + 8;
      onMember(pos, end); n++; pos = end;
    }
    return n;
  }
  const api = { gzMembers };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.GZSCAN = api;
})(typeof window !== "undefined" ? window : globalThis);
