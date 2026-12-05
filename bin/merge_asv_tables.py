#!/usr/bin/env python3
"""Merge branch-level ASV tables into one content-hash-addressed table.

Each denoising branch (illumina / pacbio / unoise) writes a pair of files:

    <branch>_asv_seqs.fasta     headers are branch-local ids
    <branch>_asv_counts.tsv      long format: asv_id<TAB>sample<TAB>count

This script:
  1. reads every pair, matching by filename prefix,
  2. upper-cases the sequences and replaces any non-IUPAC character with N,
  3. re-addresses every sequence by a truncated SHA-1 of its content
     (asv_<12 hex chars>) so that ASVs are identical across platforms/runs,
  4. sums counts for sequences seen in more than one branch,
  5. writes the canonical FASTA, wide and long count tables, and a summary.

Idempotent, deterministic, no randomness.
"""
from __future__ import annotations

import argparse
import glob
import gzip
import hashlib
import os
import sys
from collections import defaultdict

IUPAC = set("ACGTRYSWKMBDHVN")


def _open(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def read_fasta(path: str) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    buf: list[str] = []
    with _open(path) as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            elif line:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def read_long_counts(path: str) -> list[tuple[str, str, int]]:
    rows = []
    with _open(path) as fh:
        header = None
        for line in fh:
            line = line.rstrip("\n\r")
            if not line:
                continue
            f = line.split("\t")
            if header is None:
                header = [c.strip().lstrip("#").lower() for c in f]
                if not {"asv_id", "sample"}.issubset(header):
                    # not a header row after all -> treat as data with default layout
                    header = ["asv_id", "sample", "count"]
                    f = line.split("\t")
                else:
                    continue
            if len(f) < 3:
                continue
            try:
                cnt = int(float(f[2]))
            except ValueError:
                continue
            rows.append((f[0], f[1], cnt))
    return rows


def norm_seq(seq: str) -> str:
    s = seq.strip().upper()
    return "".join(c if c in IUPAC else "N" for c in s)


def asv_id(seq: str) -> str:
    return "asv_" + hashlib.sha1(seq.encode("ascii")).hexdigest()[:12]


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--seq-glob", default="*_asv_seqs.fasta")
    p.add_argument("--count-glob", default="*_asv_counts.tsv")
    p.add_argument("--out-seqs", default="asv_seqs.fasta")
    p.add_argument("--out-wide", default="asv_counts_wide.tsv")
    p.add_argument("--out-long", default="asv_counts_long.tsv")
    p.add_argument("--out-summary", default="asv_table_summary.tsv")
    p.add_argument("--out-report", default="merge_report.txt")
    args = p.parse_args(argv)

    seq_files = sorted(glob.glob(args.seq_glob))
    count_files = sorted(glob.glob(args.count_glob))
    if not seq_files:
        sys.exit("ERROR: no sequence files matched %r" % args.seq_glob)

    seqs_by_branch: dict[str, dict[str, str]] = {}
    for sf in seq_files:
        prefix = os.path.basename(sf)
        for suffix in ("_asv_seqs.fasta", "_asv_seqs.fa"):
            if prefix.endswith(suffix):
                prefix = prefix[: -len(suffix)]
                break
        seqs_by_branch[prefix] = read_fasta(sf)

    counts: dict[tuple[str, str], int] = defaultdict(int)
    sequences: dict[str, str] = {}
    orphan_ids: set[str] = set()
    branch_stats: dict[str, dict[str, int]] = {}

    for cf in count_files:
        base = os.path.basename(cf)
        for suffix in ("_asv_counts.tsv", "_asv_counts.tsv.gz"):
            if base.endswith(suffix):
                base = base[: -len(suffix)]
                break
        id2seq = seqs_by_branch.get(base)
        if id2seq is None:
            sys.exit("ERROR: counts file %r has no matching sequence file" % cf)
        n_asv = n_reads = 0
        for local_id, sample, cnt in read_long_counts(cf):
            if local_id not in id2seq:
                orphan_ids.add(local_id)
                continue
            hid = asv_id(norm_seq(id2seq[local_id]))
            sequences[hid] = norm_seq(id2seq[local_id])
            counts[(hid, sample)] += cnt
            n_asv += 1
            n_reads += cnt
        branch_stats[base] = {"asv_rows": n_asv, "reads": n_reads}

    if orphan_ids:
        sys.exit("ERROR: %d ASV ids in count tables had no sequence" % len(orphan_ids))

    if not counts:
        sys.exit("ERROR: no ASVs were produced by any denoising branch — check the per-branch "
                 "read-tracking tables and denoise logs (too strict filtering, wrong primers, or "
                 "length window not matching the amplicon)")
    samples = sorted({s for _, s in counts})
    ids = sorted(sequences)
    # order ASVs by total abundance descending (stable, deterministic)
    totals = {i: sum(counts.get((i, s), 0) for s in samples) for i in ids}
    ids.sort(key=lambda i: (-totals[i], i))

    with open(args.out_seqs, "w") as fh:
        for i in ids:
            s = sequences[i]
            fh.write(">%s\n" % i)
            for j in range(0, len(s), 80):
                fh.write(s[j : j + 80] + "\n")

    with open(args.out_wide, "w") as fh:
        fh.write("asv_id\t" + "\t".join(samples) + "\n")
        for i in ids:
            fh.write(i + "\t" + "\t".join(str(counts.get((i, s), 0)) for s in samples) + "\n")

    with open(args.out_long, "w") as fh:
        fh.write("asv_id\tsample\tcount\n")
        for i in ids:
            for s in samples:
                c = counts.get((i, s), 0)
                if c:
                    fh.write("%s\t%s\t%d\n" % (i, s, c))

    n_samples_with_data = len({s for (_, s), c in counts.items() if c > 0})
    with open(args.out_summary, "w") as fh:
        fh.write("sample\ttotal_counts\tn_asvs\tshannon_2\n")
        for s in samples:
            cvec = [counts.get((i, s), 0) for i in ids]
            tot = sum(cvec)
            rich = sum(1 for c in cvec if c > 0)
            if tot:
                rel = [c / tot for c in cvec if c > 0]
                sh = abs(-sum(r * __import__("math").log(r) for r in rel))
            else:
                sh = 0.0
            fh.write("%s\t%d\t%d\t%.4f\n" % (s, tot, rich, sh))
        fh.write("\n# per-ASV\n")
        fh.write("asv_id\ttotal_counts\tprevalence\tmean_rel_abundance\n")
        grand = sum(totals.values()) or 1
        for i in ids:
            prev = sum(1 for s in samples if counts.get((i, s), 0) > 0)
            fh.write("%s\t%d\t%d/%d\t%.6f\n" % (i, totals[i], prev, len(samples), totals[i] / grand))

    with open(args.out_report, "w") as fh:
        fh.write("branches merged: %s\n" % ", ".join(sorted(branch_stats)))
        for b, st in sorted(branch_stats.items()):
            fh.write("  %s: %d rows, %d reads\n" % (b, st["asv_rows"], st["reads"]))
        fh.write("final: %d ASVs, %d samples, %d total reads\n"
                 % (len(ids), n_samples_with_data, sum(totals.values())))
        dupes = len(sequences) != sum(len(v) for v in seqs_by_branch.values())
        fh.write("cross-branch duplicate sequences merged: %s\n" % ("yes" if dupes else "no"))

    with open("versions.yml", "w") as fh:
        fh.write("MERGE_ASV_TABLES:\n  python: %s\n" % sys.version.split()[0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())