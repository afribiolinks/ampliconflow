"""Score the AmpliconFlow shotgun result against the truth for SRR12324251 (ZymoBIOMICS D6300).
usage: python3 compare.py <app results dir with tables/> <label>
Truth: read shares from mapping 2 M read pairs to the Zymo genomes (map/counts.txt), converted to
expected 16S shares with each genome's 16S copy number and size (zymo/copies.txt)."""
import csv, sys, os
V = os.path.dirname(os.path.abspath(__file__))
app, label = sys.argv[1], sys.argv[2]

SP = {"Bacillus_subtilis": ("Bacillus", "Bacillaceae"), "Enterococcus_faecalis": ("Enterococcus", "Enterococcaceae"),
      "Escherichia_coli": ("Escherichia", "Enterobacteriaceae"), "Lactobacillus_fermentum": ("Limosilactobacillus", "Lactobacillaceae"),
      "Listeria_monocytogenes": ("Listeria", "Listeriaceae"), "Pseudomonas_aeruginosa": ("Pseudomonas", "Pseudomonadaceae"),
      "Salmonella_enterica": ("Salmonella", "Enterobacteriaceae"), "Staphylococcus_aureus": ("Staphylococcus", "Staphylococcaceae")}
cop = {l.split()[0]: (int(l.split()[1]), int(l.split()[2])) for l in open(V + "/zymo/copies.txt")}
reads = {}
for l in open(V + "/map/counts.txt"):
    p = l.split()
    if p[0] in SP: reads[p[0]] = int(p[1])
w = {s: reads[s] * cop[s][0] / cop[s][1] for s in SP}
tot = sum(w.values())
exp_g, exp_f = {}, {}
for s, (g, f) in SP.items():
    exp_g[g] = exp_g.get(g, 0) + w[s] / tot
    exp_f[f] = exp_f.get(f, 0) + w[s] / tot

def load(rank):
    rows = list(csv.DictReader(open(f"{app}/tables/taxa_{rank}.csv")))
    named = {}
    for r in rows:
        if r["taxon"].startswith("Not assigned"): continue
        t = "Escherichia" if r["taxon"] == "Escherichia/Shigella" else r["taxon"]
        named[t] = named.get(t, 0) + float(r["reads"])
    un = sum(float(r["reads"]) for r in rows if r["taxon"].startswith("Not assigned"))
    return named, un

def bc(a, b):
    keys = set(a) | set(b)
    return sum(abs(a.get(k, 0) - b.get(k, 0)) for k in keys) / sum(a.get(k, 0) + b.get(k, 0) for k in keys)

out = [f"# {label}"]
for rank, exp in (("genus", exp_g), ("family", exp_f)):
    named, un = load(rank)
    n = sum(named.values())
    obs = {k: v / n for k, v in named.items()}
    inside = sum(v for k, v in obs.items() if k in exp)
    if rank == "genus" and "Shigella" in obs:  # Shigella is E. coli at 16S level
        pass
    out.append(f"\n## {rank}: {int(n)} 16S reads named, {int(un)} not assigned at this rank "
               f"({100*n/(n+un):.1f}% named); {100*inside:.2f}% of named reads in the 8 expected taxa")
    out.append(f"{'taxon':22s} {'expected':>9s} {'app':>9s}")
    for k in sorted(exp, key=lambda k: -exp[k]):
        out.append(f"{k:22s} {100*exp[k]:8.1f}% {100*obs.get(k,0):8.1f}%")
    others = sorted(((v, k) for k, v in obs.items() if k not in exp), reverse=True)[:6]
    out.append("other: " + ", ".join(f"{k} {100*v:.2f}%" for v, k in others))
    out.append(f"Bray-Curtis app vs expected (named reads): {bc(obs, exp):.3f}")
    if rank == "genus":
        # also with Escherichia + Shigella pooled and only the expected genera renormalised
        o2 = dict(obs); o2["Escherichia"] = o2.get("Escherichia", 0) + o2.pop("Shigella", 0)
        out.append(f"Bray-Curtis with Shigella counted as Escherichia: {bc(o2, exp):.3f}")

# Bracken converted to 16S shares for the same comparison
br = {r["name"]: float(r["fraction_total_reads"]) for r in csv.DictReader(open(V + "/out/k2/bracken_G.tsv"), delimiter="\t")}
br["Escherichia"] = br.get("Escherichia", 0) + br.get("Shigella", 0)
g2s = {g: s for s, (g, f) in SP.items()}
bw = {g: br.get(g, 0) * cop[s][0] / cop[s][1] for g, s in g2s.items()}
bt = sum(bw.values())
b16 = {g: v / bt for g, v in bw.items()}
out.append("\n## Kraken 2 + Bracken (genus read shares converted to 16S shares the same way)")
for k in sorted(exp_g, key=lambda k: -exp_g[k]):
    out.append(f"{k:22s} {100*exp_g[k]:8.1f}% {100*b16[k]:8.1f}%")
out.append(f"Bray-Curtis Bracken vs expected: {bc(b16, exp_g):.3f}")

# resistance genes
truth = {}
for f in os.listdir(V + "/amr"):
    if f.endswith(".tsv"):
        for r in csv.DictReader(open(V + "/amr/" + f), delimiter="\t"):
            if r["Type"] == "AMR":
                truth[r["Element symbol"]] = f[:-4]
fam = lambda g: {"blaPDC-3": "blaPDC", "blaOXA-486": "blaOXA", "blaPC1": "blaZ"}.get(g, g)
truthf = {fam(g): s for g, s in truth.items()}
rows = list(csv.DictReader(open(f"{app}/tables/resistome_gene_families.csv")))
rc = [k for k in rows[0] if k.endswith("_reads") and k != "alleles_seen"][0]
found = {r["gene_family"]: (int(float(r[rc])), float(r["mean_identity"])) for r in rows}
tp = [g for g in truthf if g in found]
fn = [g for g in truthf if g not in found]
fp = [g for g in found if g not in truthf]
out.append(f"\n## Resistance genes: truth = AMRFinderPlus --plus on the 8 reference genomes ({len(truthf)} genes)")
out.append(f"found {len(tp)}/{len(truthf)} (recall {100*len(tp)/len(truthf):.0f}%); missed: " +
           (", ".join(f"{g} ({truthf[g]})" for g in fn) or "none"))
out.append("not in truth: " + (", ".join(f"{g} ({found[g][0]} reads, {100*found[g][1]:.1f}% id)" for g in fp) or "none"))
out.append(f"reads on true genes: {sum(found[g][0] for g in tp)}; on others: {sum(found[g][0] for g in fp)}")
print("\n".join(out))
