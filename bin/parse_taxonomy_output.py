#!/usr/bin/env python3
"""Convert vsearch taxonomy output (SINTAX tabbed output or blast6out) into the
pipeline-standard taxonomy table:

    asv_id <TAB> kingdom phylum class order family genus species

Modes
  --method sintax    : --raw is `vsearch --sintax --tabbedout` output.
  --method blast_lca : --raw is blast6out from `vsearch --usearch_global
                       --notrunclabels`; each hit's lineage is read from the
                       reference label. The assigned lineage is the majority
                       consensus of the accepted hits: a rank is kept while at
                       least --min-consensus of the hits agree on it (1.0 =
                       strict lowest common ancestor).

Reference label formats understood (blast_lca):
  * DADA2 training set   >Bacteria;Firmicutes;Bacilli;...;
  * SINTAX               >ID;tax=d:Bacteria,p:Firmicutes,...;
  * ID + lineage         >ID Bacteria;Firmicutes;...   or   >ID k__Bacteria;p__...

--seqs (optional) lists every ASV, so ASVs without any hit are written as
unassigned rows instead of being silently dropped.
"""
from __future__ import annotations

import argparse
import gzip
import re
import sys
from collections import Counter, defaultdict

RANKS = ["kingdom", "phylum", "class", "order", "family", "genus", "species"]
LETTER = {"d": "kingdom", "k": "kingdom", "p": "phylum", "c": "class",
          "o": "order", "f": "family", "g": "genus", "s": "species"}
PLACEHOLDER = {"", "unidentified", "unknown", "unassigned", "ambiguous_taxa", "na"}


def _open(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def clean(name: str) -> str:
    name = name.strip().strip('"')
    name = re.sub(r"\(\d*\.?\d+\)$", "", name)          # sintax confidence "(0.98)"
    return "" if name.lower() in PLACEHOLDER else name


def parse_sintax_tokens(text: str) -> dict:
    ranks = {r: "" for r in RANKS}
    for item in text.split(","):
        if ":" not in item:
            continue
        letter, name = item.split(":", 1)
        rank = LETTER.get(letter.strip().lower())
        if rank:
            ranks[rank] = clean(name)
    return ranks


def parse_lineage(text: str) -> dict:
    """Parse a lineage string in any of the supported formats."""
    ranks = {r: "" for r in RANKS}
    text = text.strip()
    if not text:
        return ranks
    m = re.search(r"tax=([^;]*)", text)
    if m:
        return parse_sintax_tokens(m.group(1))
    parts = [p.strip() for p in re.split(r"[;\t]", text) if p.strip()]
    prefixed = [p for p in parts if re.match(r"^[a-zA-Z]__", p)]
    if prefixed:
        for p in prefixed:
            rank = LETTER.get(p[0].lower())
            if rank:
                ranks[rank] = clean(p[3:].replace("_", " ") if rank == "species" else p[3:])
        return ranks
    for i, p in enumerate(parts[: len(RANKS)]):
        ranks[RANKS[i]] = clean(p)
    return ranks


def lineage_from_label(label: str) -> dict:
    """blast6out target label (full reference header with --notrunclabels)."""
    if "tax=" in label:
        return parse_lineage(label)
    if re.search(r"\s", label.strip()):
        return parse_lineage(label.split(None, 1)[1])     # ">ID lineage"
    if ";" in label:
        return parse_lineage(label)                       # DADA2 trainset: header is the lineage
    return {r: "" for r in RANKS}


def parse_sintax(path):
    out = {}
    with _open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            f = line.split("\t")
            sid = f[0].lstrip(">").split(";")[0].split()[0]
            # col 4 = predictions that pass --sintax_cutoff; col 2 = all predictions
            tax_field = f[3] if len(f) >= 4 else (f[1] if len(f) >= 2 else "")
            out[sid] = parse_sintax_tokens(tax_field)
    return out


def consensus(lineages, min_frac):
    result = {r: "" for r in RANKS}
    if not lineages:
        return result
    n = len(lineages)
    pool = lineages
    for r in RANKS:
        counts = Counter(l[r] for l in pool)
        value, k = counts.most_common(1)[0]
        if not value and k == len(pool):
            continue                                  # rank absent from every remaining hit (gap)
        if not value or k / n < min_frac:
            break
        result[r] = value
        pool = [l for l in pool if l[r] == value]   # lower ranks must be nested in the call
    return result


def read_ref_lineages(path):
    """first header token -> lineage, for blast6out files written without --notrunclabels"""
    ref = {}
    if not path:
        return ref
    with _open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                hdr = line[1:].strip()
                ref[hdr.split()[0]] = lineage_from_label(hdr)
    return ref


def parse_blast(raw_path, min_frac, ref_path=None):
    ref = None
    hits = defaultdict(list)
    with _open(raw_path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            lin = lineage_from_label(f[1])
            if not any(lin.values()):
                if ref is None:
                    ref = read_ref_lineages(ref_path)
                lin = ref.get(f[1].split()[0], lin)
            hits[f[0].split(";")[0].split()[0]].append(lin)
    return {q: consensus(l, min_frac) for q, l in hits.items()}


def read_ids(path):
    ids = []
    with _open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.append(line[1:].strip().split(";")[0].split()[0])
    return ids


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--raw", required=True)
    p.add_argument("--ref", help="reference FASTA; used when blast6out labels carry no lineage")
    p.add_argument("--seqs", help="ASV FASTA; every ASV gets a row")
    p.add_argument("--min-consensus", type=float, default=0.51)
    p.add_argument("--out", default="asv_taxonomy.tsv")
    p.add_argument("--method", choices=["sintax", "blast_lca"], default="sintax")
    args = p.parse_args(argv)

    if not 0 < args.min_consensus <= 1:
        sys.exit("ERROR: --min-consensus must be in (0, 1]")

    table = parse_sintax(args.raw) if args.method == "sintax" else parse_blast(args.raw, args.min_consensus, args.ref)
    ids = read_ids(args.seqs) if args.seqs else sorted(table)
    for i in ids:
        table.setdefault(i, {r: "" for r in RANKS})

    with open(args.out, "w") as fh:
        fh.write("asv_id\t" + "\t".join(RANKS) + "\n")
        for sid in sorted(table):
            fh.write(sid + "\t" + "\t".join(table[sid][r] for r in RANKS) + "\n")

    n_assigned = sum(1 for v in table.values() if v["kingdom"])
    sys.stderr.write("%s: %d/%d ASVs assigned at least to kingdom\n" % (args.method, n_assigned, len(table)))
    if table and n_assigned == 0:
        sys.stderr.write("WARNING: nothing was assigned — check that the reference headers carry "
                         "a lineage (see --help for supported formats)\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
