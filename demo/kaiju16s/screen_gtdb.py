#!/usr/bin/env python3
"""Remove 16S genes that do not belong to their GTDB genome (contaminating contigs in an assembly).

    python3 screen_gtdb.py <gtdb_ssu_lineages.tsv> <screen.tsv> <out-exclude.txt>

screen.tsv: id, identity, NCBI lineage of the best NCBI RefSeq 16S (type strain) match (from gtdb_screen.js).
A GTDB 16S gene is dropped when it is >= 97 % identical to an NCBI type-strain 16S filed in a different major phylum
or class (e.g. an Enterococcus 16S in a "Veillonella" genome, an Escherichia 16S in a "Collinsella" MAG). Known
naming differences between the two taxonomies (Mycoplasmatota in Bacillota, Betaproteobacteria in
Gammaproteobacteria, Bacteroidota classes, archaeal phyla ...) are not counted, because only well-separated
groups that both taxonomies define the same way are compared.
"""
import re, sys
lin_f, scr_f, out_f = sys.argv[1:4]
PHYLA = {"Pseudomonadota", "Bacillota", "Actinomycetota", "Bacteroidota", "Cyanobacteriota", "Campylobacterota", "Spirochaetota"}
CLASSES = {"Bacilli", "Clostridia", "Negativicutes", "Gammaproteobacteria", "Alphaproteobacteria", "Actinomycetes", "Coriobacteriia"}
base = lambda x: re.sub(r"_[A-Z]+$", "", x or "")
lin = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1:] for l in open(lin_f) if not l.startswith("#")}
drop = []
for l in open(scr_f):
    i, idn, L = l.rstrip("\n").split("\t"); N = L.split(";") + [""] * 7; g = lin[i]
    if float(idn) < 0.97 or N[0] == "Organelle":
        continue
    gp, np_, gc, nc = base(g[1]), N[1], base(g[2]), N[2]
    if (gp in PHYLA and np_ in PHYLA and gp != np_) or (gc in CLASSES and nc in CLASSES and gc != nc):
        drop.append((i, idn, ";".join(g[:6]), ";".join(N[:6])))
with open(out_f, "w") as fh:
    fh.write("# id\tidentity_to_NCBI\tGTDB_lineage\tNCBI_lineage_of_best_match\n")
    for d in drop: fh.write("\t".join(d) + "\n")
print(f"{len(drop)} of {len(lin)} GTDB 16S genes flagged as contaminants")
