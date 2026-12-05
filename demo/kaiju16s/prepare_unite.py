#!/usr/bin/env python3
"""UNITE general FASTA release (fungal ITS) -> FASTA + lineage table for build_index.py --custom.

    python3 prepare_unite.py <sh_general_release_dynamic_DD.MM.YYYY.fasta> <out-dir> [--min-len=300]

Input: the "UNITE general FASTA release for Fungi" (https://unite.ut.ee/repository.php; licence CC BY 4.0), one
representative or reference sequence per species hypothesis (SH), dynamic thresholds. Use the main file (ITS region
only), not the _dev file (which keeps flanking rRNA). Headers:
  >Inosperma_mutatum|PV889391|SH2037086.10FU|reps|k__Fungi;p__Basidiomycota;...;g__Inosperma;s__Inosperma_mutatum
Placeholder names are turned into unassigned ranks, so they are never counted as taxa: "unidentified",
"..._gen_Incertae_sedis" / "_fam_" / "_ord_" / "_cls_" / "_phy_", and species "Genus_sp".
Output: unite_its.fna.gz (ids = SH accession) and unite_its_lineages.tsv (id, kingdom .. species).
"""
import gzip
import os
import re
import sys

args = [a for a in sys.argv[1:] if not a.startswith("--")]
opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
src, out = args
min_len = int(opts.get("min-len", 300))
os.makedirs(out, exist_ok=True)
PREFIX = ["k__", "p__", "c__", "o__", "f__", "g__", "s__"]


def clean(rank, name):
    if not name or name == "unidentified" or re.search(r"_(gen|fam|ord|cls|phy)_Incertae_sedis$", name):
        return ""
    if rank == 6:
        if re.search(r"_sp\.?$", name):
            return ""
        return name.replace("_", " ")
    return name


def records(path):
    head, seq = None, []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if head:
                    yield head, "".join(seq)
                head, seq = line[1:].strip(), []
            else:
                seq.append(line.strip())
    if head:
        yield head, "".join(seq)


kept = short = bad = 0
with gzip.open(os.path.join(out, "unite_its.fna.gz"), "wt", compresslevel=6) as fa, open(os.path.join(out, "unite_its_lineages.tsv"), "w") as tsv:
    tsv.write("# id\tkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies (UNITE)\n")
    for head, seq in records(src):
        f = head.split("|")
        if len(f) < 5:
            bad += 1
            continue
        sh, tax = f[2], f[-1].split(";")
        if len(tax) != 7 or any(not t.startswith(p) for t, p in zip(tax, PREFIX)):
            bad += 1
            continue
        if len(seq) < min_len:
            short += 1
            continue
        lin = [clean(i, t[3:]) for i, t in enumerate(tax)]
        fa.write(">" + sh + "\n" + seq.upper().replace("U", "T") + "\n")
        tsv.write(sh + "\t" + "\t".join(lin) + "\n")
        kept += 1
print(f"kept {kept} species hypotheses; {short} shorter than {min_len} bases, {bad} with an unreadable header")
