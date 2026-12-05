import csv, json, sys, collections, os
M = sys.argv[1]; TR = json.load(open(M + '/truth3.json'))
RANKS = ['phylum', 'cls', 'order', 'family', 'genus']; COL = {'phylum': 'phylum', 'cls': 'class', 'order': 'order', 'family': 'family', 'genus': 'genus'}
BUCK = ('Not assigned at this rank', 'Unclassified', 'Rare (below minimum abundance)')
def fasta(f):
    out = []
    if not os.path.exists(f): return out
    for b in open(f).read().split('>')[1:]: out.append(''.join(b.split('\n')[1:]).upper().replace('U', 'T'))
    return out
def expected(T, rank):
    c = collections.Counter()
    for e in T:
        if e.get(rank): c[e[rank]] += e['share']
    n = sum(c.values()); return {k: v / n for k, v in c.items()}
def score(c, tot, T, rank):
    named = {k: v for k, v in c.items() if k}; nt = sum(named.values()); p = {k: v / nt for k, v in named.items()} if nt else {}
    E = expected(T, rank); det = {k for k, v in p.items() if v >= 0.001}; tp = det & set(E)
    return dict(named=round(nt / tot, 3) if tot else 0, detected=len(det), expected=len(E), precision=round(len(tp) / len(det), 3) if det else 0,
                recall=round(len(tp) / len(E), 3), unexpected_share=round(sum(v for k, v in p.items() if k not in E), 4),
                bray_curtis=round(0.5 * sum(abs(p.get(k, 0) - E.get(k, 0)) for k in set(p) | set(E)), 3))
def variants(f, col, exp):
    out = {r: collections.Counter() for r in RANKS}; tot = 0; nv = ex = 0
    for x in csv.DictReader(open(f)):
        n = int(x[col]);
        if not n: continue
        tot += n; nv += 1; ex += bool(exp) and any(x['sequence'] in e for e in exp)
        for r in RANKS: out[r][x[COL[r]] or None] += n
    return out, tot, dict(variants=nv, exact=ex if exp else None)
def taxa(d):
    out = {}; tot = 0
    for r in RANKS:
        c = collections.Counter()
        for x in csv.DictReader(open(d + '/taxa_%s.csv' % COL[r])): c[None if x['taxon'] in BUCK else x['taxon']] += int(x['reads'])
        out[r] = c; tot = sum(c.values())
    return out, tot, {}
def dada2(d, exp):
    seq = dict(zip([l[1:].strip() for l in open(d + '/asvs.fasta') if l.startswith('>')], [l.strip() for l in open(d + '/asvs.fasta') if not l.startswith('>')]))
    cnt = {r['']: int(list(r.values())[1]) for r in csv.DictReader(open(d + '/seqtab.csv'))}; tax = {r['']: r for r in csv.DictReader(open(d + '/taxa_boot80.csv'))}
    out = {r: collections.Counter() for r in RANKS}; tot = 0
    for i, n in cnt.items():
        if not n: continue
        tot += n
        for r, c in zip(RANKS, ['Phylum', 'Class', 'Order', 'Family', 'Genus']): v = tax[i][c]; out[r][None if v == 'NA' else v] += n
    return out, tot, dict(variants=sum(1 for n in cnt.values() if n), exact=sum(1 for i, n in cnt.items() if n and any(seq[i] in e for e in exp)) if exp else None)
res = {}
for d in ('mock-16', 'mock-18', 'mock-22'):
    T = TR[d]; exp = fasta(M + '/repo/data/%s/source/expected-sequences.fasta' % d); col = d.replace('-', ''); A = M + '/app3/%s/' % d
    meth = {'DADA2 + assignTaxonomy (real)': dada2(M + '/dada2_' + d, exp),
            'App variants + naive Bayes': variants(A + 'variants_nb/variant_table.csv', col, exp),
            'App variants + Kaiju-style': variants(A + 'variants_kaiju/variant_table.csv', col, exp),
            'App reads, Kaiju-style': taxa(A + 'classify_kaiju/tables'),
            'App reads, Kraken-style': taxa(A + 'classify_kraken/tables')}
    br = collections.Counter({x['name']: int(x['new_est_reads']) for x in csv.DictReader(open(A + 'classify_kraken/tables/bracken/%s.genus.bracken' % col), delimiter='\t')})
    res[d] = {}
    for k, (c, tot, ex) in meth.items(): res[d][k] = dict(ex, genus=score(c['genus'], tot, T, 'genus'), family=score(c['family'], tot, T, 'family'), phylum=score(c['phylum'], tot, T, 'phylum'))
    res[d]['App reads, Kraken-style + Bracken'] = dict(genus=score(br, sum(br.values()), T, 'genus'))
json.dump(res, open(M + '/mock_scores.json', 'w'), indent=1)
for d, v in res.items():
    print('\n== %s (%d strains; expected genera %d, families %d)' % (d, len(TR[d]), v['DADA2 + assignTaxonomy (real)']['genus']['expected'], v['DADA2 + assignTaxonomy (real)']['family']['expected']))
    print('%-36s %5s %5s | %-30s | %-30s' % ('', 'SVs', 'exact', 'genus: named prec  rec   BC', 'family: named prec rec  BC'))
    for k, x in v.items():
        g = x['genus']; f = x.get('family')
        print('%-36s %5s %5s | %5.3f %5.3f %5.3f %5.3f       | %s' % (k, x.get('variants', ''), x.get('exact', '') if x.get('exact') is not None else '', g['named'], g['precision'], g['recall'], g['bray_curtis'],
              '%5.3f %5.3f %5.3f %5.3f' % (f['named'], f['precision'], f['recall'], f['bray_curtis']) if f else ''))
# mean absolute error of family shares (percentage points), vs the expected composition and vs DADA2 on the same reads
print('\nFamily shares, mean absolute error in percentage points (over expected + observed families)')
for d in ('mock-16', 'mock-18', 'mock-22'):
    T = TR[d]; exp = fasta(M + '/repo/data/%s/source/expected-sequences.fasta' % d); col = d.replace('-', ''); A = M + '/app3/%s/' % d
    def prof(c):
        named = {k: v for k, v in c['family'].items() if k}; n = sum(named.values()); return {k: v / n for k, v in named.items()}
    D = prof(dada2(M + '/dada2_' + d, exp)[0]); E = expected(T, 'family')
    rows = {'App variants + naive Bayes': prof(variants(A + 'variants_nb/variant_table.csv', col, exp)[0]), 'App variants + Kaiju-style': prof(variants(A + 'variants_kaiju/variant_table.csv', col, exp)[0]),
            'App reads, Kaiju-style': prof(taxa(A + 'classify_kaiju/tables')[0]), 'App reads, Kraken-style': prof(taxa(A + 'classify_kraken/tables')[0]), 'DADA2 + assignTaxonomy (real)': D}
    for k, p in rows.items():
        mae = lambda q: 100 * sum(abs(p.get(t, 0) - q.get(t, 0)) for t in set(p) | set(q)) / len(set(p) | set(q))
        res[d][k]['family_mae_pp_vs_expected'] = round(mae(E), 2); res[d][k]['family_mae_pp_vs_dada2'] = round(mae(D), 2)
        print('  %-8s %-32s vs expected %5.2f   vs DADA2 %5.2f' % (d, k, mae(E), mae(D)))
json.dump(res, open(M + '/mock_scores.json', 'w'), indent=1)
