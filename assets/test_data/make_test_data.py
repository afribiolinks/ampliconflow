#!/usr/bin/env python3
"""Generate the tiny synthetic dataset used by the ampliconflow CI tests.

Creates:
  reads/illumina/<sample>_R1.fastq.gz, <sample>_R2.fastq.gz   (2 x 185 bp)
  reads/longread_pacbio/<sample>.fastq.gz                      (full-length)
  reads/longread_ont/<sample>.fastq.gz                         (full-length)
  reads/its/<sample>_R1.fastq.gz, <sample>_R2.fastq.gz
  db/mock_16s_train.fa.gz, db/mock_its_train.fa.gz
  samplesheet_*.csv, metadata.tsv

Sequences are random but generated with a fixed seed, so the dataset is
byte-reproducible apart from gzip timestamps.
"""
from __future__ import annotations

import gzip
import os
import random

random.seed(20260101)
OUT = os.path.dirname(os.path.abspath(__file__))

PRIMER_16S_F = "CCTACGGGAGGCAGCAG"          # 17 bp, concrete (no IUPAC codes)
PRIMER_16S_R = "GACTACAGGGTATCTAATCC"       # 21 bp, concrete 805R-like
PRIMER_FULL_F = "AGAGTTTGATCATGGCTCAG"      # 27F-like, concrete
PRIMER_FULL_R = "GGTTACCTTGTTACGACTT"       # 1492R-like, concrete
PRIMER_ITS_F = "CTTGGTCATTTAGAGGAAGTAA"     # ITS1F
PRIMER_ITS_R = "GCTGCGTTCTTCATCGATGC"       # ITS2

COMP = {"A": "T", "T": "A", "G": "C", "C": "G"}


def rc(s):
    return "".join(COMP[c] for c in reversed(s))


def rnd_seq(n):
    return "".join(random.choice("ACGT") for _ in range(n))


def mutate(seq, rate, rng):
    out = []
    for c in seq:
        if rng.random() < rate:
            out.append(rng.choice([b for b in "ACGT" if b != c]))
        else:
            out.append(c)
    return "".join(out)


def qual_string(seq, err_positions, rng):
    """Phred+33 string with realistic variation: errors get modest quality."""
    out = []
    for i in range(len(seq)):
        if i in err_positions:
            out.append(chr(33 + rng.randint(22, 30)))
        else:
            r = rng.random()
            q = 40 if r < 0.80 else 38 if r < 0.90 else 35 if r < 0.96 else 30
            out.append(chr(33 + q))
    return "".join(out)


def write_fastq(path, records):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(path, "wt") as fh:
        for name, seq, qual in records:
            fh.write("@%s\n%s\n+\n%s\n" % (name, seq, qual))


# ---------------------------------------------------------------------------
# Build mock 16S templates (full length ~1450 bp) with a taxonomy
# ---------------------------------------------------------------------------
PHyla = ["Acidobactera", "Firmicutopsida", "Bacteroidetes", "Actinobacteria"]
genera = ["GenusA", "GenusB", "GenusC", "GenusD", "GenusE", "GenusF",
         "GenusG", "GenusH", "GenusI", "GenusJ", "GenusK", "GenusL"]

templates = {}          # name -> full-length sequence
taxonomy = {}            # name -> "; "-joined taxonomy string
for i, g in enumerate(genera):
    ph = PHyla[i % len(PHyla)]
    name = "sp%02d" % (i + 1)
    # conserved-ish 16S-like architecture: alternating conserved/variable blocks
    cons = rnd_seq(200)
    seq = "".join([cons[:100], rnd_seq(250), cons[100:150], rnd_seq(300),
                   cons[150:200], rnd_seq(350), cons[:80], rnd_seq(200)])
    seq = seq[:1450]
    templates[name] = seq
    taxonomy[name] = "Bacteria; %s; Class%d; Order%d; Family%d; %s; %s %s" % (
        ph, i % 4 + 1, i % 3 + 1, i % 6 + 1, g, g, "sativum" if i % 2 else "vulgare")

# two chimeric templates (A|B hybrids) to exercise chimera removal
chim1 = templates["sp01"][:700] + templates["sp05"][700:]
chim2 = templates["sp03"][:600] + templates["sp08"][600:]
templates["chimera1"] = chim1
templates["chimera2"] = chim2

# amplicon window for the "V3-V4-like" short test (160 bp insert)
V34_START = 500
V34_LEN = 160

# ---------------------------------------------------------------------------
# Illumina short-read library
# ---------------------------------------------------------------------------
rng = random.Random(20260101)
communities = {
    # sample -> (template weights, n pairs)
    "SAMPLE_A": ([("sp01", 30), ("sp02", 25), ("sp03", 20), ("sp04", 10), ("sp05", 10),
                  ("chimera1", 3)], 500),
    "SAMPLE_B": ([("sp06", 30), ("sp07", 25), ("sp08", 20), ("sp02", 12), ("sp09", 10),
                  ("chimera2", 2)], 500),
    "SAMPLE_C": ([("sp10", 28), ("sp11", 24), ("sp12", 20), ("sp04", 14), ("sp01", 12),
                  ("sp05", 4)], 500),
    "MOCK01":    ([("sp%02d" % i, 1) for i in range(1, 9)], 400),
    "BLANK01":  ([("sp11", 5), ("sp12", 3)], 60),
    "BLANK02":  ([("sp06", 4), ("sp11", 4)], 45),
}

for sample, (comps, n_pairs) in communities.items():
    pool = []
    for tname, w in comps:
        pool += [tname] * w
    recs_r1, recs_r2 = [], []
    for k in range(n_pairs):
        tname = rng.choice(pool)
        ins = templates[tname][V34_START:V34_START + V34_LEN]
        amp = PRIMER_16S_F + ins + rc(PRIMER_16S_R)   # 17 + 160 + 20 = 197
        r1 = mutate(amp[:185], 0.010, rng)
        r2 = mutate(rc(amp[-185:]), 0.012, rng)
        e1 = {i for i in range(185) if r1[i] != amp[i]}
        e2 = {i for i in range(185) if r2[i] != rc(amp[-185:])[i]}
        q1 = qual_string(r1, e1, rng)
        q2 = qual_string(r2, e2, rng)
        rid = "%s:%06d" % (sample, k + 1)
        recs_r1.append((rid, r1, q1))
        recs_r2.append((rid, r2, q2))
    write_fastq(os.path.join(OUT, "reads", "illumina", "%s_R1.fastq.gz" % sample), recs_r1)
    write_fastq(os.path.join(OUT, "reads", "illumina", "%s_R2.fastq.gz" % sample), recs_r2)

# ---------------------------------------------------------------------------
# Long-read libraries (PacBio HiFi-like and ONT-like)
# ---------------------------------------------------------------------------
# Error rates are deliberately low so that the ONT/UNOISE branch can recover
# the true template sequences as abundant centroids (UNOISE-style denoising
# needs exact/near-exact copies above --vsearch_minsize), and so that DADA2's
# PacBio error model has enough clean reads to learn from.
lr_communities = {
    "LR_SAMPLE_A": ([("sp01", 30), ("sp02", 20), ("sp03", 20), ("sp04", 20),
                     ("chimera1", 3)], 500),
    "LR_SAMPLE_B": ([("sp07", 30), ("sp08", 25), ("sp09", 25), ("sp10", 15)], 500),
    "LR_MOCK02":   ([("sp%02d" % i, 1) for i in range(1, 9)], 2000),
}
for platform, err_rate in (("longread_pacbio", 0.002), ("longread_ont", 0.001)):
    for sample, (comps, n_reads) in lr_communities.items():
        pool = []
        for tname, w in comps:
            pool += [tname] * w
        recs = []
        for k in range(n_reads):
            tname = rng.choice(pool)
            full = templates[tname]
            amp = PRIMER_FULL_F + full + rc(PRIMER_FULL_R)
            seq = mutate(amp, err_rate, rng)
            errs = {i for i in range(len(amp)) if seq[i] != amp[i]}
            q = qual_string(seq, errs, rng)
            recs.append(("%s:%06d" % (sample, k + 1), seq, q))
        write_fastq(os.path.join(OUT, "reads", platform, "%s.fastq.gz" % sample), recs)

# ---------------------------------------------------------------------------
# ITS library
# ---------------------------------------------------------------------------
ITS_F_LEN = 230   # "18S" piece
ITS2_LEN = 260   # ITS2 region
ITS_G_LEN = 230  # "28S" piece
its_templates, its_taxonomy = {}, {}
fungi_genera = ["Ascomyces", "Basidioceps", "Mucoromyces", "Chytridium", "Glomeromyc"]
for i, g in enumerate(fungi_genera * 2):
    name = "fung%02d" % (i + 1)
    its_templates[name] = rnd_seq(ITS_F_LEN) + rnd_seq(ITS2_LEN) + rnd_seq(ITS_G_LEN)
    its_taxonomy[name] = "Fungi; %sPhylum; %sClass; %sOrder; %sFamily; %s; %s albus" % (
        "Asco" if i % 2 else "Basidio", "Class%d" % (i % 3 + 1), "Order%d" % (i % 4 + 1),
        "Family%d" % (i % 5 + 1), g, g)

its_communities = {
    "ITS_SAMPLE_A": ([("fung01", 30), ("fung02", 25), ("fung03", 20), ("fung06", 15)], 450),
    "ITS_SAMPLE_B": ([("fung04", 30), ("fung05", 25), ("fung07", 20), ("fung08", 15)], 450),
    "ITS_BLANK01": ([("fung09", 5), ("fung10", 4)], 50),
}
for sample, (comps, n_pairs) in its_communities.items():
    pool = []
    for t, w in comps:
        pool += [t] * w
    recs_r1, recs_r2 = [], []
    for k in range(n_pairs):
        tname = rng.choice(pool)
        ins = its_templates[tname][ITS_F_LEN:ITS_F_LEN + ITS2_LEN]
        amp = PRIMER_ITS_F + ins + rc(PRIMER_ITS_R)   # 23 + 260 + 20 = 303
        r1 = mutate(amp[:185], 0.010, rng)
        r2 = mutate(rc(amp[-185:]), 0.012, rng)
        e1 = {i for i in range(185) if r1[i] != amp[i]}
        e2 = {i for i in range(185) if r2[i] != rc(amp[-185:])[i]}
        recs_r1.append(("%s:%06d" % (sample, k + 1), r1, qual_string(r1, e1, rng)))
        recs_r2.append(("%s:%06d" % (sample, k + 1), r2, qual_string(r2, e2, rng)))
    write_fastq(os.path.join(OUT, "reads", "its", "%s_R1.fastq.gz" % sample), recs_r1)
    write_fastq(os.path.join(OUT, "reads", "its", "%s_R2.fastq.gz" % sample), recs_r2)

# ---------------------------------------------------------------------------
# Reference databases (DADA2-formatted)
# ---------------------------------------------------------------------------
def write_db(path, entries, tax):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(path, "wt") as fh:
        for name in entries:
            fh.write(">%s %s\n" % (name, tax[name]))
            s = entries[name]
            for j in range(0, len(s), 80):
                fh.write(s[j:j + 80] + "\n")

real_16s = {k: v for k, v in templates.items() if not k.startswith("chimera")}
write_db(os.path.join(OUT, "db", "mock_16s_train.fa.gz"), real_16s, taxonomy)
real_its = {k: v for k, v in its_templates.items()}
write_db(os.path.join(OUT, "db", "mock_its_train.fa.gz"), real_its, its_taxonomy)

# ---------------------------------------------------------------------------
# Samplesheets and metadata
# ---------------------------------------------------------------------------
R = "reads"  # relative to the samplesheet directory
with open(os.path.join(OUT, "samplesheet_illumina.csv"), "w") as fh:
    fh.write("sample,platform,fastq_1,fastq_2,marker,primer_f,primer_r,control_type\n")
    for s in communities:
        fh.write("%s,illumina,%s/illumina/%s_R1.fastq.gz,%s/illumina/%s_R2.fastq.gz,16S,"
                 "%s,%s,%s\n" % (s, R, s, R, s, PRIMER_16S_F, PRIMER_16S_R,
                                 "negative" if s.startswith("BLANK") else
                                 ("positive" if s.startswith("MOCK") else "")))

with open(os.path.join(OUT, "samplesheet_longread.csv"), "w") as fh:
    fh.write("sample,platform,fastq_1,fastq_2,marker,primer_f,primer_r,control_type\n")
    for s, plat in (("LR_SAMPLE_A", "pacbio"), ("LR_SAMPLE_B", "pacbio"),
                    ("LR_MOCK02", "ont")):
        fh.write("%s,%s,%s/%s/%s.fastq.gz,,16S,%s,%s,%s\n"
                 % (s, plat, R, "longread_pacbio" if plat == "pacbio" else "longread_ont",
                    s, PRIMER_FULL_F, PRIMER_FULL_R,
                    "positive" if "MOCK" in s else ""))

with open(os.path.join(OUT, "samplesheet_longread_ont.csv"), "w") as fh:
    fh.write("sample,platform,fastq_1,fastq_2,marker,primer_f,primer_r,control_type\n")
    fh.write("LR_SAMPLE_B,ont,%s/longread_ont/LR_SAMPLE_B.fastq.gz,,16S,%s,%s,\n"
             % (R, PRIMER_FULL_F, PRIMER_FULL_R))
    fh.write("LR_MOCK02,ont,%s/longread_ont/LR_MOCK02.fastq.gz,,16S,%s,%s,positive\n"
             % (R, PRIMER_FULL_F, PRIMER_FULL_R))

with open(os.path.join(OUT, "samplesheet_its.csv"), "w") as fh:
    fh.write("sample,platform,fastq_1,fastq_2,marker,primer_f,primer_r,control_type\n")
    for s in its_communities:
        fh.write("%s,illumina,%s/its/%s_R1.fastq.gz,%s/its/%s_R2.fastq.gz,ITS,%s,%s,%s\n"
                 % (s, R, s, R, s, PRIMER_ITS_F, PRIMER_ITS_R,
                    "negative" if "BLANK" in s else ""))

with open(os.path.join(OUT, "metadata.tsv"), "w") as fh:
    fh.write("sample\tcondition\tbatch\tcontrol_type\n")
    fh.write("SAMPLE_A\ttreated\tA\t\n")
    fh.write("SAMPLE_B\tcontrol\tA\t\n")
    fh.write("SAMPLE_C\ttreated\tB\t\n")
    fh.write("MOCK01\tmock\tA\tpositive\n")
    fh.write("BLANK01\tblank\tA\tnegative\n")
    fh.write("BLANK02\tblank\tA\tnegative\n")
    fh.write("LR_SAMPLE_A\ttreated\tB\t\n")
    fh.write("LR_SAMPLE_B\tcontrol\tB\t\n")
    fh.write("LR_MOCK02\tmock\tB\tpositive\n")
    fh.write("ITS_SAMPLE_A\ttreated\tC\t\n")
    fh.write("ITS_SAMPLE_B\tcontrol\tC\t\n")
    fh.write("ITS_BLANK01\tblank\tC\tnegative\n")

print("test data written to", OUT)