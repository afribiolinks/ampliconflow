#!/usr/bin/env python3
"""Expected NCBI lineage and share of each strain of the mockrobiota mock communities.

    python3 mock_truth.py <names.dmp> <rankedlineage.dmp> <mockrobiota/data> <out.json> mock-16 mock-18 mock-22

Strain names (or lineage strings) from <mock>/source/taxonomy.tsv are matched to NCBI taxonomy through
names.dmp (scientific names and synonyms), then to their genus, family ... through rankedlineage.dmp.
"""
import json, sys
names, ranked, data, out, mocks = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:]
MANUAL = {'Bacteroides vulgatus': ('Phocaeicola vulgatus', 'Phocaeicola', 'Bacteroidaceae', 'Bacteroidales', 'Bacteroidia', 'Bacteroidota')}
def binom(s):
    s = s.split(';')[-1].replace('_', ' ').replace('[', '').replace(']', '')
    w = s.split(); return ' '.join(w[:2]) if len(w) >= 2 and w[1] not in ('sp.', 'sp') else w[0]
M = {d: [(l.split('\t')[0], float(l.split('\t')[1])) for l in open('%s/%s/source/taxonomy.tsv' % (data, d)).read().strip().split('\n')[1:]] for d in mocks}
want = {binom(s) for v in M.values() for s, _ in v}; tid = {}
for l in open(names):
    p = l.split('\t|\t')
    if p[1] in want and (p[1] not in tid or p[3].startswith('scientific')): tid[p[1]] = p[0]
need = set(tid.values()); lin = {}
for l in open(ranked):
    p = [x.strip() for x in l.rstrip('\t|\n').split('\t|\t')]
    if p[0] in need: lin[p[0]] = dict(species=p[2] or p[1], genus=p[3], family=p[4], order=p[5], cls=p[6], phylum=p[7])
res = {}
for d, v in M.items():
    res[d] = []
    for s, a in v:
        q = binom(s); e = dict(strain=s, share=a, query=q, **lin.get(tid.get(q), {}))
        if q in MANUAL: e.update(zip(('species', 'genus', 'family', 'order', 'cls', 'phylum'), MANUAL[q]), manual=True)
        res[d].append(e)
json.dump(res, open(out, 'w'), indent=1)
