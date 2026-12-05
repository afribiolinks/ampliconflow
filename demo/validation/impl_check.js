// the app's Faith's PD and UniFrac code vs phyloseq / R on identical tables and trees
const A = require(process.argv[2]), fs = require('fs'), dir = process.argv[3];
function parseNewick(s) {
  let i = 0; const parent = [], len = [], name = [], children = [];
  const node = () => { const id = parent.length; parent.push(-1); len.push(0); name.push(''); children.push([]); return id; };
  function sub() { const v = node();
    if (s[i] === '(') { i++; for (;;) { const c = sub(); parent[c] = v; children[v].push(c); if (s[i] === ',') { i++; continue; } if (s[i] === ')') { i++; break; } } }
    let nm = ''; while (i < s.length && !':,);'.includes(s[i])) nm += s[i++]; name[v] = nm.replace(/^'|'$/g, '');
    if (s[i] === ':') { i++; let x = ''; while (i < s.length && !',);'.includes(s[i])) x += s[i++]; len[v] = Number(x); }
    return v; }
  const root = sub();
  // renumber: tips 0..n-1 then internal
  const tips = [], inner = []; for (let v = 0; v < parent.length; v++) (children[v].length ? inner : tips).push(v);
  const map = new Map(); tips.forEach((v, k) => map.set(v, k)); inner.forEach((v, k) => map.set(v, tips.length + k));
  const N = parent.length, P = new Int32Array(N), L = new Float64Array(N), C = Array.from({ length: N }, () => []);
  for (let v = 0; v < N; v++) { P[map.get(v)] = parent[v] < 0 ? -1 : map.get(parent[v]); L[map.get(v)] = len[v]; for (const c of children[v]) C[map.get(v)].push(map.get(c)); }
  const R = map.get(root), order = []; const st = [[R, 0]];
  while (st.length) { const t = st[st.length - 1]; if (t[1] < C[t[0]].length) st.push([C[t[0]][t[1]++], 0]); else { order.push(t[0]); st.pop(); } }
  return { T: { n: tips.length, parent: P, len: L, children: C, order, root: R }, names: tips.map((v) => name[v]) };
}
const csv = (f) => fs.readFileSync(f, 'utf8').trim().split('\n').map((l) => l.split(',').map((x) => x.replace(/^"|"$/g, '')));
const { T, names } = parseNewick(fs.readFileSync(dir + '/tree_used.nwk', 'utf8').trim());
const otu = csv(dir + '/otu_used.csv'), samples = otu[0].slice(1), row = new Map(otu.slice(1).map((r) => [r[0], r.slice(1).map(Number)]));
const counts = samples.map((_, s) => names.map((nm) => (row.get(nm) || [])[s] || 0));
const alpha = csv(dir + '/alpha.csv'); let maxPD = 0;
alpha.slice(1).forEach((r) => { const s = samples.indexOf(r[0]); maxPD = Math.max(maxPD, Math.abs(A.faithPD(T, counts[s]) - Number(r[3])) / Number(r[3])); });
const out = { faithPD_max_rel_diff: maxPD };
for (const [k, w] of [['unifrac', false], ['wunifrac', true]]) {
  const Rm = csv(dir + '/' + k + '.csv'), rs = Rm[0].slice(1), mine = A.unifrac(T, counts, w); let mx = 0;
  for (let a = 0; a < rs.length; a++) for (let b = 0; b < rs.length; b++) mx = Math.max(mx, Math.abs(mine[samples.indexOf(rs[a])][samples.indexOf(rs[b])] - Number(Rm[a + 1][b + 1])));
  out[k + '_max_abs_diff'] = mx;
}
console.log(dir.split('/').pop(), JSON.stringify(out));
