#!/usr/bin/env python3
"""Test-only helper: emulate what DADA2 would emit for the synthetic Illumina
data so the pure-Python stages of the pipeline can be exercised without R.

Geometry of the mock library (see make_test_data.py):
    amplicon = F(17) + insert(160) + rc(R)(21) = 198 bp
    R1 = amp[:185]   -> insert = s1[17:177]
    R2 = rc(amp[13:]) -> insert = rc(s2)[4:164]
Each read pair is attributed to its closest reference template (the true
source), producing a clean 12-ASV table plus a handful of low-abundance
"error" ASVs.
"""
import gzip
import os
import sys
from collections import Counter

COMP = {"A": "T", "T": "A", "G": "C", "C": "G"}


def rc(s):
    return "".join(COMP[c] for c in reversed(s))


def read_fastq(path):
    with gzip.open(path, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            seq = fh.readline().strip()
            fh.readline()
            fh.readline()
            yield seq


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    d, name = {}, None
    with op(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                name = line[1:].split()[0]
                d[name] = ""
            elif name:
                d[name] += line.strip()
    return d


PF, PR = sys.argv[2], sys.argv[3]
DB = read_fasta(sys.argv[5])
WINDOWS = {n: s[500:660] for n, s in DB.items()}
OUT = sys.argv[4]

counts = Counter()
noise = Counter()
for fn in sorted(os.listdir(sys.argv[1])):
    if not fn.endswith("_R1.fastq.gz"):
        continue
    sample = fn[: -len("_R1.fastq.gz")]
    p1 = os.path.join(sys.argv[1], fn)
    p2 = os.path.join(sys.argv[1], fn.replace("_R1.fastq.gz", "_R2.fastq.gz"))
    for s1, s2 in zip(read_fastq(p1), read_fastq(p2)):
        ins = s1[len(PF):len(PF) + 160]
        best, bd = None, 99
        for name, w in WINDOWS.items():
            d = sum(1 for a, b in zip(ins, w) if a != b)
            if d < bd:
                bd, best = d, name
        if bd <= 6:
            counts[(best, sample)] += 1
        else:
            noise[(sample, ins)] += 1

seqs = sorted({n for (n, s) in counts})
ids = {n: "%s_asv_%05d" % (OUT, i) for i, n in enumerate(seqs, 1)}
with open(OUT + "_asv_seqs.fasta", "w") as fh:
    for n in seqs:
        fh.write(">%s\n%s\n" % (ids[n], WINDOWS[n]))
with open(OUT + "_asv_counts.tsv", "w") as fh:
    fh.write("asv_id\tsample\tcount\n")
    for (n, s), v in sorted(counts.items()):
        fh.write("%s\t%s\t%d\n" % (ids[n], s, v))

sys.stderr.write("templates: %d, reads attributed: %d, noisy reads: %d\n"
                 % (len(seqs), sum(counts.values()), sum(noise.values())))