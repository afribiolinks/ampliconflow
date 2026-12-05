#!/usr/bin/env python3
"""Filter (or flag) ASVs against a reference-chimera keep-list.

`--keep` is a plain list of ASV ids deemed non-chimeric (produced by
VSEARCH_UCHIME_REF). With --remove true the chimeric ASVs are dropped from the
sequence and count outputs; with --remove false everything is kept and only
the flag table is written.
"""
from __future__ import annotations

import argparse
import sys


def read_ids(path: str) -> set[str]:
    ids = set()
    with open(path) as fh:
        for line in fh:
            v = line.strip().lstrip(">").split()[0] if line.strip() else ""
            if v:
                ids.add(v)
    return ids


def read_fasta(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--seqs", required=True)
    p.add_argument("--counts", required=True, help="wide TSV: asv_id + per-sample counts")
    p.add_argument("--keep", required=True, help="list of non-chimeric ASV ids")
    p.add_argument("--remove", default="false",
                   help="true = drop chimeras; false = keep and flag only")
    p.add_argument("--out-seqs", required=True)
    p.add_argument("--out-counts", required=True)
    p.add_argument("--out-flagged", required=True)
    args = p.parse_args(argv)
    do_remove = str(args.remove).lower() in {"true", "t", "1", "yes"}

    keep = read_ids(args.keep)

    with open(args.counts) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    counts = {r[0]: r[1:] for r in rows}
    all_ids = [r[0] for r in rows]

    chimera_ids = [i for i in all_ids if i not in keep]

    with open(args.out_flagged, "w") as fh:
        fh.write("asv_id\tis_ref_chimera\ttotal_counts\n")
        tot = {}
        for i in all_ids:
            try:
                t = sum(int(float(x)) for x in counts[i])
            except ValueError:
                t = 0
            tot[i] = t
        for i in all_ids:
            fh.write("%s\t%s\t%d\n" % (i, "yes" if i not in keep else "no", tot[i]))

    retained = {i for i in all_ids if (do_remove and i in keep) or (not do_remove)}
    # keep any sequence present in the FASTA but absent from the counts table
    seq_ids = [n for n, _ in read_fasta(args.seqs)]
    extra = {i for i in seq_ids if i not in counts and (not do_remove or i in keep)}

    with open(args.out_seqs, "w") as fh:
        for name, seq in read_fasta(args.seqs):
            if name in retained or name in extra:
                fh.write(">%s\n" % name)
                for j in range(0, len(seq), 80):
                    fh.write(seq[j : j + 80] + "\n")

    with open(args.out_counts, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for i in all_ids:
            if i in retained:
                fh.write(i + "\t" + "\t".join(counts[i]) + "\n")

    sys.stderr.write("reference-chimeric ASVs: %d (%s)\n"
                     % (len(chimera_ids), "removed" if do_remove else "flagged only"))
    with open("versions.yml", "w") as fh:
        fh.write("FILTER_CHIMERA_REF:\n  python: %s\n" % sys.version.split()[0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())