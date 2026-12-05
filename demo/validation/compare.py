import csv, sys, math, json, re, collections, numpy as np
V = sys.argv[1]
SAMP = ["F3D0","F3D1","F3D141","F3D142","F3D143","F3D144","F3D145","F3D146","F3D147","F3D148","F3D149","F3D150","F3D2","F3D3","F3D5","F3D6","F3D7","F3D8","F3D9"]
def rd(f): return list(csv.DictReader(open(f)))
def fasta(f):
    out, k = {}, None
    for l in open(f):
        l = l.strip()
        if l.startswith('>'): k = l[1:].split()[0]; out[k] = ''
        elif k: out[k] += l.upper()
    return out
res = {}
# ---------- ASVs
dseq = fasta(V + '/dada2/asvs.fasta'); dtab = {r['id']: r for r in rd(V + '/dada2/seqtab_id.csv')}
app = rd(V + '/app/variants_nb80/variant_table.csv'); appk = {r['variant']: r for r in rd(V + '/app/variants_kaiju/variant_table.csv')}
aseq = {r['variant']: r['sequence'] for r in app}
dset, aset = set(dseq.values()), set(aseq.values())
dreads = {i: sum(int(dtab[i][s]) for s in SAMP + ['Mock']) for i in dseq}; areads = {r['variant']: sum(int(r[s]) for s in SAMP + ['Mock']) for r in app}
shared = dset & aset
res['asvs'] = dict(dada2=len(dset), app=len(aset), shared=len(shared),
  dada2_reads_in_shared=round(sum(n for i, n in dreads.items() if dseq[i] in shared) / sum(dreads.values()), 4),
  app_reads_in_shared=round(sum(n for i, n in areads.items() if aseq[i] in shared) / sum(areads.values()), 4),
  app_reads_total=sum(areads.values()), dada2_reads_total=sum(dreads.values()))
# app-only ASVs: distance to nearest DADA2 ASV (substitutions, same length) / substring?
def ham(a, b): return sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))
only = [s for s in aset - dset]
near = collections.Counter()
dl = list(dset)
for s in only:
    m = min(ham(s, t) for t in dl); near[min(m, 10)] += 1
res['app_only_nearest_dada2_mismatches'] = dict(sorted(near.items()))
# ---------- mock community
mock = fasta(V + '/dl/MiSeq_SOP/HMP_MOCK.v35.fasta')
def mock_eval(seqs, counts):
    tot = sum(counts.values()); hit = {k: any(s in m for m in mock.values()) for k, s in seqs.items() if counts.get(k, 0) > 0}
    return dict(variants_in_mock=sum(1 for k in hit), exact_to_mock_strains=sum(hit.values()), reads_in_exact=round(sum(counts[k] for k, h in hit.items() if h) / tot, 4))
res['mock'] = dict(dada2=mock_eval(dseq, {i: int(dtab[i]['Mock']) for i in dseq}), app=mock_eval(aseq, {r['variant']: int(r['Mock']) for r in app}))
# ---------- taxonomy of shared ASVs (same sequence): app naive Bayes 80 vs DADA2 assignTaxonomy 80, app Kaiju-style vs DADA2 80
dtax = {}
for mb in ('50', '80'):
    for r in rd(V + '/dada2/taxa_boot%s.csv' % mb): dtax.setdefault(mb, {})[dseq[r['']]] = [r[c] if r[c] != 'NA' else '' for c in ('Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus')]
def agree(appmap, ref, rank):
    c = collections.Counter()
    for s in shared:
        a, d = appmap[s][rank], ref[s][rank]
        c['same' if a == d and a else 'both_unassigned' if not a and not d else 'app_only' if a and not d else 'dada2_only' if d and not a else 'different'] += 1
    return dict(c)
nb = {r['sequence']: [r['domain'], r['phylum'], r['class'], r['order'], r['family'], r['genus']] for r in app}
ka = {r['sequence']: [r['domain'], r['phylum'], r['class'], r['order'], r['family'], r['genus']] for r in appk.values()}
res['taxonomy_shared_asvs'] = {f'{n}_vs_dada2_boot{mb}_{["phylum","family","genus"][i]}': agree(m, dtax[mb], rk) for n, m in (('app_nb80', nb), ('app_kaiju', ka)) for mb in ('80',) for i, rk in enumerate((1, 4, 5))}
res['taxonomy_shared_asvs']['app_nb80_vs_dada2_boot50_genus'] = agree(nb, dtax['50'], 5)
# ---------- genus composition per sample (DADA2 + boot80 vs app NB80), reads named to genus
def genus_profile(seqs_counts):
    out = {}
    for s in SAMP + ['Mock']:
        c = collections.Counter()
        for g, n in seqs_counts(s): c[g or '(no genus)'] += n
        t = sum(c.values()); out[s] = {g: v / t for g, v in c.items()}
    return out
dprof = genus_profile(lambda s: [(dtax['80'][dseq[i]][5], int(dtab[i][s])) for i in dseq])
aprof = genus_profile(lambda s: [(r['genus'], int(r[s])) for r in app])
def bc(p, q): ks = set(p) | set(q); return 0.5 * sum(abs(p.get(k, 0) - q.get(k, 0)) for k in ks)
res['genus_profile_dada2_vs_app_nb80'] = dict(median_bray_curtis=round(float(np.median([bc(dprof[s], aprof[s]) for s in SAMP])), 4), max=round(max(bc(dprof[s], aprof[s]) for s in SAMP), 4), mock=round(bc(dprof['Mock'], aprof['Mock']), 4))
# ---------- Kraken 2 / Bracken: real vs app, genus profiles
def kreport_genus(f):
    c = {}
    for l in open(f):
        p = l.rstrip('\n').split('\t')
        if len(p) >= 6 and p[3].strip() == 'G': c[p[5].strip()] = int(p[1])
    return c
def bracken_genus(f):
    return {r['name']: int(r['new_est_reads']) for r in csv.DictReader(open(f), delimiter='\t')}
def norm(c): t = sum(c.values()) or 1; return {k: v / t for k, v in c.items()}
import glob, os
appk_dir = V + '/app/classify_kraken/tables/'
kk = []; bb = []; kraken_vs_dada = []; kaiju_vs_dada = []
for s in SAMP + ['Mock']:
    real = kreport_genus(V + '/k2out/%s.kreport' % s)
    mine = kreport_genus(appk_dir + 'kreports/%s.kreport' % s)
    kk.append(bc(norm(real), norm(mine)))
    rb = bracken_genus(V + '/k2out/%s.bracken_G' % s)
    ab_f = [f for f in glob.glob(appk_dir + 'bracken/%s*genus*' % s) + glob.glob(appk_dir + 'bracken/%s*.bracken' % s)]
    if ab_f:
        try: ab = bracken_genus(ab_f[0]); bb.append(bc(norm(rb), norm(ab)))
        except Exception as e: pass
    if s in SAMP:
        dg = {k: v for k, v in dprof[s].items() if k != '(no genus)'}
        kraken_vs_dada.append(bc(norm(rb), norm(dg)))
res['kraken2_genus_real_vs_app'] = dict(median_bray_curtis=round(float(np.median(kk)), 4), max=round(max(kk), 4))
res['bracken_genus_real_vs_app'] = dict(n=len(bb), median_bray_curtis=round(float(np.median(bb)), 4) if bb else None, max=round(max(bb), 4) if bb else None)
res['real_bracken_vs_dada2_genus_named_reads'] = dict(median_bray_curtis=round(float(np.median(kraken_vs_dada)), 4))
# per-read genus agreement, real Kraken 2 vs app Kraken-style (read ids)
names = {}
for l in open(V + '/taxonomy/names.dmp'):
    p = l.split('\t|\t')
    if p[3].startswith('scientific name'): names[p[0]] = p[1]
res['bracken_files'] = sorted(os.listdir(appk_dir + 'bracken'))[:4]
# ---------- diversity: app (own ASVs, NJ tree, rarefied) vs standard (DADA2 + MAFFT/FastTree + phyloseq, rarefied)
def mat(f):
    r = list(csv.reader(open(f))); h = r[0][1:]; return h, {(a, b): float(x) for row in r[1:] for a, (b, x) in zip([row[0]] * len(h), zip(h, row[1:]))}
def mantel(f1, f2):
    h1, m1 = mat(f1); h2, m2 = mat(f2); ss = [s for s in SAMP if s in h1 and s in h2]
    x = [m1[(a, b)] for i, a in enumerate(ss) for b in ss[i + 1:]]; y = [m2[(a, b)] for i, a in enumerate(ss) for b in ss[i + 1:]]
    return round(float(np.corrcoef(x, y)[0, 1]), 3)
A = V + '/app/variants_nb80/tables/'; ST = V + '/cmp/std_rare/'
res['beta_app_vs_standard_pearson'] = dict(bray_curtis=mantel(A + 'bray_curtis_distances.csv', ST + 'bray.csv'), unweighted_unifrac=mantel(A + 'unweighted_unifrac_distances.csv', ST + 'unifrac.csv'), weighted_unifrac=mantel(A + 'weighted_unifrac_distances.csv', ST + 'wunifrac.csv'))
res['tree_nj_vs_fasttree_same_asvs_pearson'] = dict(unweighted_unifrac=mantel(V + '/cmp/app_nj_raw/unifrac.csv', V + '/cmp/app_ft_raw/unifrac.csv'), weighted_unifrac=mantel(V + '/cmp/app_nj_raw/wunifrac.csv', V + '/cmp/app_ft_raw/wunifrac.csv'))
aa = {r['sample']: r for r in rd(A + 'alpha_diversity.csv')}; sa = {r['sample']: r for r in rd(ST + 'alpha.csv')}
from scipy.stats import spearmanr
res['alpha_app_vs_standard_spearman'] = {k: round(float(spearmanr([float(aa[s][ka]) for s in SAMP], [float(sa[s][kb]) for s in SAMP])[0]), 3) for k, ka, kb in (('observed', [c for c in aa['F3D0'] if c.startswith('observed')][0], 'observed'), ('shannon', 'shannon', 'shannon'), ('faith_pd', 'faith_pd', 'faith_pd'))}
res['permanova_app'] = rd(A + 'permanova.csv')
res['permanova_standard'] = rd(ST + 'permanova.csv')
json.dump(res, open(V + '/cmp/summary.json', 'w'), indent=1)
print(json.dumps(res, indent=1))
# mock-only Kraken / Bracken agreement
mk = bc(norm(kreport_genus(V + '/k2out/Mock.kreport')), norm(kreport_genus(appk_dir + 'kreports/Mock.kreport')))
mb = bc(norm(bracken_genus(V + '/k2out/Mock.bracken_G')), norm(bracken_genus(appk_dir + 'bracken/Mock.genus.bracken')))
gut_k = [bc(norm(kreport_genus(V + '/k2out/%s.kreport' % s)), norm(kreport_genus(appk_dir + 'kreports/%s.kreport' % s))) for s in SAMP]
gut_b = [bc(norm(bracken_genus(V + '/k2out/%s.bracken_G' % s)), norm(bracken_genus(appk_dir + 'bracken/%s.genus.bracken' % s))) for s in SAMP]
extra = dict(kraken_mock_bc=round(mk, 4), bracken_mock_bc=round(mb, 4), kraken_gut_median_bc=round(float(np.median(gut_k)), 4), bracken_gut_median_bc=round(float(np.median(gut_b)), 4))
res.update(extra); json.dump(res, open(V + '/cmp/summary.json', 'w'), indent=1); print(extra)
