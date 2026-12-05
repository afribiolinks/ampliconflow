import csv, sys, collections, json
M = sys.argv[1]; BUCK = ('Not assigned at this rank', 'Unclassified', 'Rare (below minimum abundance)'); out = {}
for d in ('mock-24', 'mock-25'):
    E = collections.Counter()
    for l in open(M + '/repo/data/%s/source/taxonomy.tsv' % d).read().strip().split('\n')[1:]:
        n, a = l.split('\t'); E[n.split()[0]] += float(a)
    for ref in ('ncbi_kaiju', 'unite_kaiju'):
        c = collections.Counter(); tot = 0
        for x in csv.DictReader(open(M + '/its/%s/%s/tables/taxa_genus.csv' % (d, ref))):
            tot += int(x['reads'])
            if x['taxon'] not in BUCK: c[x['taxon']] += int(x['reads'])
        nt = sum(c.values()); p = {k: v / nt for k, v in c.items()}
        res = {}
        for thr in (0.001, 0.0001):
            det = {k for k, v in p.items() if v >= thr}; tp = det & set(E)
            res['precision_%g' % thr] = round(len(tp) / len(det), 3) if det else 0; res['recall_%g' % thr] = round(len(tp) / len(E), 3)
        res['named_to_genus'] = round(nt / tot, 3); res['bray_curtis'] = round(0.5 * sum(abs(p.get(k, 0) - E.get(k, 0)) for k in set(p) | set(E)), 3)
        res['unexpected_share'] = round(sum(v for k, v in p.items() if k not in E), 4)
        res['top'] = sorted(((round(100 * v, 2), k) for k, v in p.items()), reverse=True)[:9]
        out.setdefault(d, {})[ref] = res
        print(d, ref, {k: v for k, v in res.items() if k != 'top'}); print('   ', res['top'])
    print('   expected', sorted(((round(100 * v, 2), k) for k, v in E.items()), reverse=True))
json.dump(out, open(M + '/its_scores.json', 'w'), indent=1)
