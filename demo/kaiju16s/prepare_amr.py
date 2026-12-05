#!/usr/bin/env python3
"""Prepare the antimicrobial-resistance gene reference set for the shotgun mode.

Source: NCBI AMRFinderPlus database (Reference Gene Catalog; public domain, US government work)
  https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest/
    AMR_CDS.fa                  nucleotide coding sequences
    ReferenceGeneCatalog.txt    allele, gene family, class, subclass, type, subtype, scope ...
    version.txt

Kept: acquired resistance genes (type AMR, subtype AMR). Left out: point-mutation genes (subtype POINT:
e.g. gyrA, parC, which every strain of a species carries; matching reads would wrongly look like
resistance), susceptible alleles, and the virulence and stress (metal/biocide) genes.

Writes <out>/amr.fna.gz and <out>/amr_lineages.tsv: id, then the 7 ranks used by the index
  AMR | class | subclass | gene family | allele | - | -

Usage: python3 prepare_amr.py <amrfinder-db-dir> <out-dir>
then:  python3 build_index.py - <index-dir> --custom=<out>/amr.fna.gz:<out>/amr_lineages.tsv --marker=AMR \
         --ranks=type,class,subclass,gene_family,allele,-,- --cutoffs=0.9,0.9,0.9,0.9,0.99,2,2 --min-len=150 \
         --source="NCBI AMRFinderPlus Reference Gene Catalog <version>, acquired resistance genes"
"""
import csv
import gzip
import os
import sys

src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
rows = list(csv.DictReader(open(os.path.join(src, "ReferenceGeneCatalog.txt")), delimiter="\t"))
keep = {}
for r in rows:
    if r["type"] != "AMR" or r["subtype"] != "AMR":
        continue
    for acc in (r["genbank_protein_accession"], r["refseq_protein_accession"]):
        if acc:
            keep[acc] = r

seen, n_in, n_out = set(), 0, 0
with gzip.open(os.path.join(out, "amr.fna.gz"), "wt") as fa, open(os.path.join(out, "amr_lineages.tsv"), "w") as tsv:
    name, buf = None, []

    def flush():
        global n_out
        if name is None:
            return
        f = name.split("|")
        r = keep.get(f[0]) or keep.get(f[1] if len(f) > 1 else "")
        seq = "".join(buf).upper()
        if r is None or not seq or seq in seen:
            return
        seen.add(seq)
        allele = r["allele"] or (f[4] if len(f) > 4 else r["gene_family"])
        rid = f[0]
        fa.write(">%s %s\n%s\n" % (rid, allele, seq))
        tsv.write("\t".join([rid, "AMR", r["class"] or "OTHER", r["subclass"] or r["class"] or "OTHER", r["gene_family"] or allele, allele, "", ""]) + "\n")
        n_out += 1

    for line in open(os.path.join(src, "AMR_CDS.fa")):
        if line.startswith(">"):
            flush()
            name, buf = line[1:].strip().split()[0], []
            n_in += 1
        else:
            buf.append(line.strip())
    flush()
ver = open(os.path.join(src, "version.txt")).read().strip() if os.path.exists(os.path.join(src, "version.txt")) else ""
with open(os.path.join(out, "download_date.txt"), "w") as fh:
    fh.write((open(os.path.join(src, "download_date.txt")).read().strip() if os.path.exists(os.path.join(src, "download_date.txt")) else "") + "\n")
print("AMR_CDS records %d -> acquired resistance genes kept %d (database version %s)" % (n_in, n_out, ver))
