#!/usr/bin/env python3
"""GTDB species-representative 16S rRNA genes -> FASTA + lineage table for build_index.py --custom.

    python3 prepare_gtdb.py <bac120_ssu_reps.fna.gz> <ar53_ssu_reps.fna.gz> <out-dir> [--min-len=1000] [--exclude=contaminant_ssu.tsv]

Input: genomic_files_reps/{bac120,ar53}_ssu_reps.fna.gz from https://data.gtdb.ecogenomic.org/releases/latest/
(one 16S gene per GTDB species cluster; headers ">ACCESSION d__...;p__...;...;s__Genus species [locus_tag=..] ...").
Output: gtdb_ssu.fna.gz and gtdb_ssu_lineages.tsv (id, domain .. species; GTDB names without the d__ prefixes,
including GTDB's lettered suffixes such as Burkholderiaceae_C, which mark groups split by genome phylogeny).
Sequences shorter than --min-len (partial genes from fragmented assemblies) are left out, and so are the ids listed
in --exclude (first column): 16S genes from contaminating contigs found by gtdb_screen.js + screen_gtdb.py.
GTDB is licensed CC BY-SA 4.0 (Parks et al. 2022, Nucleic Acids Research 50:D785–D794).
"""
import gzip
import os
import re
import sys

args = [a for a in sys.argv[1:] if not a.startswith("--")]
opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
bac, arc, out = args
min_len = int(opts.get("min-len", 1000))
exclude = set(l.split("\t")[0].strip() for l in open(opts["exclude"]) if not l.startswith("#")) if opts.get("exclude") else set()
os.makedirs(out, exist_ok=True)
PREFIX = ["d__", "p__", "c__", "o__", "f__", "g__", "s__"]


def records(path):
    head, seq = None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if head:
                    yield head, "".join(seq)
                head, seq = line[1:].strip(), []
            else:
                seq.append(line.strip())
    if head:
        yield head, "".join(seq)


kept = short = bad = excluded = 0
with gzip.open(os.path.join(out, "gtdb_ssu.fna.gz"), "wt", compresslevel=6) as fa, open(os.path.join(out, "gtdb_ssu_lineages.tsv"), "w") as tsv:
    tsv.write("# id\tdomain\tphylum\tclass\torder\tfamily\tgenus\tspecies (GTDB)\n")
    for path in (bac, arc):
        for head, seq in records(path):
            acc, rest = head.split(" ", 1)
            if acc in exclude:
                excluded += 1
                continue
            tax = re.split(r"\s\[", rest, maxsplit=1)[0].strip().split(";")
            if len(tax) != 7 or any(not t.startswith(p) for t, p in zip(tax, PREFIX)):
                bad += 1
                continue
            if len(seq) < min_len:
                short += 1
                continue
            lin = [t[3:] for t in tax]
            fa.write(">" + acc + "\n" + seq.upper() + "\n")
            tsv.write(acc + "\t" + "\t".join(lin) + "\n")
            kept += 1
print(f"kept {kept} sequences; {short} shorter than {min_len} bases, {excluded} excluded as contaminants, {bad} with an unreadable taxonomy")
