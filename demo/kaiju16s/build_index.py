#!/usr/bin/env python3
"""Build a Kaiju-style FM-index of NCBI RefSeq 16S for the browser demo.

Kaiju (Menzel, Ng & Krogh 2016) classifies each read by finding maximum exact
matches (MEMs) against an FM-index (Burrows-Wheeler transform + occurrence
counts + sampled suffix array) of a reference database, and assigns the read
to the lowest common ancestor (LCA) of the reference sequences with the best
score. Kaiju indexes proteins; 16S rRNA is not protein-coding, so this index
uses the same structure over nucleotide sequences (alphabet $ A C G T).

Inputs (from https://ftp.ncbi.nlm.nih.gov):
  refseq/TargetedLoci/{Bacteria,Archaea}/*.16SrRNA.fna.gz   sequences
  refseq/TargetedLoci/{Bacteria,Archaea}/*.16SrRNA.gbff.gz  accession -> taxid
  pub/taxonomy/new_taxdump/new_taxdump.tar.gz               rankedlineage.dmp, nodes.dmp

Output directory (all text, for static hosting):
  manifest.json      sizes, C array, sample rate, file list, provenance
  bwt.N.txt          BWT, 2 bits per symbol, gzip + base64, split in chunks
  dollar.txt         rows whose BWT symbol is '$' and their SA values (gzip+base64)
  sa.N.txt           SA value of every SA_RATE-th row (gzip + base64)
  refs.json.gz.txt   per reference: accession, start, length, end row, lineage index; lineage table

Organelle references (optional, recommended): chloroplast 16S and mitochondrial
small-subunit rRNA genes from RefSeq plastid / mitochondrion genomes, extracted with
extract_organelle_rrna.py into <organelle-dir>/*.tsv. They are indexed under a separate
domain, "Organelle", so reads from plant chloroplasts or mitochondria are labelled as such
(lineage: Organelle; Chloroplast|Mitochondria; host group; host order; host family)
instead of being misnamed as Cyanobacteriota or Pseudomonadota, the way SILVA labels them.

Usage: python3 build_index.py <download-dir> <out-dir> [species-to-exclude.txt] [--organelles=<dir>]
       (the exclude list is only for leave-out accuracy tests)

Other marker genes from RefSeq Targeted Loci (same index format), e.g. fungal ITS:
  python3 build_index.py <its-download-dir> <out-dir> --loci=fungi.ITS --taxdump=<dir with rankedlineage.dmp>
      --top=kingdom --marker=ITS --min-len=300 --cutoffs=0,0.75,0.809,0.812,0.885,0.943,0.995
  Any other reference set (e.g. antimicrobial resistance genes, see prepare_amr.py):
  python3 build_index.py - <out-dir> --custom=<seqs.fna.gz>:<lineages.tsv> --marker=AMR
      --ranks=type,class,subclass,gene_family,allele,-,- --cutoffs=0.9,0.9,0.9,0.9,0.99,2,2
  (lineages.tsv: id, then 7 tab-separated ranks; ids are the first word of the FASTA headers)
  (cutoffs: identity needed per rank, kingdom/domain..species; ITS class..genus from Vu et al. 2019,
   species 99.5% because 98.41% named a wrong species for 15% of reads from species missing from the index)
Needs numpy and pydivsufsort.
"""
from __future__ import annotations

import base64
import datetime
import gzip
import json
import os
import re
import sys

import numpy as np
import pydivsufsort

SA_RATE = 32
CHUNK = 9_000_000          # bytes of base64 per file (artifact text files must stay < 16 MB)
MIN_LEN = 800
RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]
IUPAC_TO_BASE = {"R": "A", "Y": "C", "K": "G", "M": "A", "S": "C", "W": "A",
                 "B": "C", "D": "A", "H": "A", "V": "A", "N": "A", "U": "T"}


def read_fasta_gz(path):
    name, desc, buf = None, None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, desc, "".join(buf)
                parts = line[1:].strip().split(None, 1)
                name, desc, buf = parts[0], (parts[1] if len(parts) > 1 else ""), []
            else:
                buf.append(line.strip())
    if name:
        yield name, desc, "".join(buf)


def taxids_from_gbff(path):
    out, acc = {}, None
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("VERSION"):
                acc = line.split()[1]
            elif acc and '/db_xref="taxon:' in line:
                out.setdefault(acc, int(line.split("taxon:")[1].split('"')[0]))
            elif line.startswith("//"):
                acc = None
    return out


def lineages(dump_dir, wanted, top="domain"):
    ranks = {}
    with open(os.path.join(dump_dir, "nodes.dmp")) as fh:
        for line in fh:
            f = line.split("\t|\t", 3)
            t = int(f[0])
            if t in wanted:
                ranks[t] = f[2]
    lin = {}
    with open(os.path.join(dump_dir, "rankedlineage.dmp")) as fh:
        for line in fh:
            t = int(line.split("\t", 1)[0])
            if t not in wanted:
                continue
            f = [x.strip() for x in line.rstrip("\t|\n").split("\t|\t")]
            # tax_id, tax_name, species, genus, family, order, class, phylum, kingdom, domain
            name, species, genus, family, order, cls, phylum, kingdom, domain = f[1:10]
            rank = ranks.get(t, "")
            if rank == "species":
                species = name
            elif rank == "genus":
                genus, species = name, ""
            elif not species and rank not in ("", "no rank", "strain", "subspecies", "serotype", "biotype"):
                species = ""
            lin[t] = [kingdom if top == "kingdom" else domain, phylum, cls, order, family, genus, species]
    return lin


def lineage_taxids(dump_dir, wanted, top="domain"):
    """NCBI taxid of each of the 7 ranks for every wanted taxid (0 where the rank is missing), from
    taxidlineage.dmp + nodes.dmp; used for Kraken-format reports. Empty if taxidlineage.dmp is absent."""
    tl = os.path.join(dump_dir, "taxidlineage.dmp")
    if not os.path.exists(tl):
        return {}
    anc = {}
    with open(tl) as fh:
        for line in fh:
            t = int(line.split("\t", 1)[0])
            if t in wanted:
                anc[t] = [int(x) for x in line.split("\t|\t")[1].split("\t|")[0].split()] + [t]
    need = set(x for v in anc.values() for x in v)
    rank = {}
    with open(os.path.join(dump_dir, "nodes.dmp")) as fh:
        for line in fh:
            f = line.split("\t|\t", 3)
            t = int(f[0])
            if t in need:
                rank[t] = f[2]
    first = ("kingdom",) if top == "kingdom" else ("domain", "superkingdom")
    slots = [first, ("phylum",), ("class",), ("order",), ("family",), ("genus",), ("species",)]
    out = {}
    for t, a in anc.items():
        ids = [0] * 7
        for x in a:
            for i, names in enumerate(slots):
                if rank.get(x) in names:
                    ids[i] = x
        out[t] = ids
    return out


ORG_GROUP = {"Viridiplantae": "Plants", "Metazoa": "Animals", "Fungi": "Fungi"}
PER_FAMILY = {"chloroplast": 8, "mitochondria": 8}
ANIMAL_PER_FAMILY = 1          # animal mitochondrial 12S is rarely amplified; keep the index small


def organelle_refs(org_dir, dump_dir):
    """Organelle rRNA genes, de-duplicated and thinned to a few per host family."""
    rows = []
    for f in sorted(os.listdir(org_dir)):
        if f.endswith(".tsv"):
            for line in open(os.path.join(org_dir, f)):
                kind, acc, t, _org, _prod, seq = line.rstrip("\n").split("\t")
                if t != "None":
                    rows.append((kind, acc, int(t), seq.upper()))
    want = set(r[2] for r in rows)
    ranks = {}
    lin = {}
    with open(os.path.join(dump_dir, "rankedlineage.dmp")) as fh:
        for line in fh:
            t = int(line.split("\t", 1)[0])
            if t in want:
                f = [x.strip() for x in line.rstrip("\t|\n").split("\t|\t")]
                lin[t] = f              # tax_id, name, species, genus, family, order, class, phylum, kingdom, domain
    seen, per_family, per_genus = set(), {}, set()
    for kind, acc, t, seq in sorted(rows, key=lambda r: r[1]):
        f = lin.get(t)
        if f is None or len(seq) < 600 or len(seq) > 4000 or seq in seen:
            continue
        genus, family, order, phylum, kingdom = f[3], f[4], f[5], f[7], f[8]
        suffix = " (chloroplast)" if kind == "chloroplast" else " (mitochondria)"
        group = (phylum or kingdom or "other eukaryotes") if kind == "chloroplast" else ORG_GROUP.get(kingdom, phylum or "other eukaryotes")
        fam_key = (kind, family or order or group)
        cap = ANIMAL_PER_FAMILY if kind == "mitochondria" and kingdom == "Metazoa" else PER_FAMILY[kind]
        if (kind, genus) in per_genus or per_family.get(fam_key, 0) >= cap:
            continue
        seen.add(seq)
        per_genus.add((kind, genus))
        per_family[fam_key] = per_family.get(fam_key, 0) + 1
        L = ["Organelle", "Chloroplast" if kind == "chloroplast" else "Mitochondria", group + suffix,
             (order + suffix) if order else "", (family + suffix) if family and order else "", "", ""]
        yield kind, acc, t, L, seq


def b64gz(arr_bytes):
    return base64.b64encode(gzip.compress(arr_bytes, compresslevel=9, mtime=0)).decode()


def write_chunks(out_dir, prefix, text):
    names = []
    for i in range(0, len(text), CHUNK):
        n = f"{prefix}.{i // CHUNK}.txt"
        with open(os.path.join(out_dir, n), "w") as fh:
            fh.write(text[i:i + CHUNK])
        names.append(n)
    return names


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    src, out = args[0], args[1]
    exclude = set(l.strip() for l in open(args[2])) if len(args) > 2 else set()
    os.makedirs(out, exist_ok=True)
    loci = opts.get("loci", "bacteria.16SrRNA,archaea.16SrRNA").split(",")
    taxdump = opts.get("taxdump", src)
    top = opts.get("top", "domain")
    marker = opts.get("marker", "16S")
    min_len = int(opts.get("min-len", MIN_LEN))
    cutoffs = [float(x) for x in opts["cutoffs"].split(",")] if "cutoffs" in opts else None
    ranks = [top] + RANKS[1:]

    # ---- references with lineage ----------------------------------------------
    custom = opts.get("custom")
    if custom:
        ranks = opts.get("ranks", ",".join(ranks)).split(",")
        cfa, ctsv = custom.split(":")
        clin = {}
        for line in open(ctsv):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 8 and not line.startswith("#"):
                clin[f[0]] = f[1:8]
        acc2tax = {a: i + 1 for i, a in enumerate(clin)}           # pseudo "taxids"
        lin = {acc2tax[a]: L for a, L in clin.items()}
        taxl = {}
        loci = []
    else:
        acc2tax = {}
        for g in loci:
            acc2tax.update(taxids_from_gbff(os.path.join(src, g + ".gbff.gz")))
        lin = lineages(taxdump, set(acc2tax.values()), top)
        taxl = lineage_taxids(taxdump, set(acc2tax.values()), top)

    refs, lineage_table, lineage_index, lineage_tax = [], [], {}, []
    seqs = []
    skipped = {"short": 0, "no_taxid": 0, "no_lineage": 0}
    for fa in ([custom.split(":")[0]] if custom else [os.path.join(src, x + ".fna.gz") for x in loci]):
        for acc, desc, seq in read_fasta_gz(fa):
            seq = seq.upper()
            if len(seq) < min_len:
                skipped["short"] += 1
                continue
            t = acc2tax.get(acc)
            if t is None:
                skipped["no_taxid"] += 1
                continue
            L = lin.get(t)
            if L is None:
                skipped["no_lineage"] += 1
                continue
            if L[6] and L[6] in exclude:
                skipped.setdefault("excluded", 0)
                skipped["excluded"] += 1
                continue
            seq = re.sub(r"[^ACGT]", lambda m: IUPAC_TO_BASE.get(m.group(0), "A"), seq)
            key = "\t".join(L)
            if key not in lineage_index:
                lineage_index[key] = len(lineage_table)
                lineage_table.append(L)
                lineage_tax.append([x if L[k] else 0 for k, x in enumerate(taxl.get(t, [0] * 7))])
            refs.append({"acc": acc, "taxid": t, "lin": lineage_index[key], "len": len(seq)})
            seqs.append(seq)
    print(f"references: {len(refs)}  lineages: {len(lineage_table)}  skipped: {skipped}", flush=True)
    n_bact = len(refs)
    org_counts = {}
    if opts.get("organelles"):
        for kind, acc, t, L, seq in organelle_refs(opts["organelles"], src):
            seq = re.sub(r"[^ACGT]", lambda m: IUPAC_TO_BASE.get(m.group(0), "A"), seq)
            key = "\t".join(L)
            if key not in lineage_index:
                lineage_index[key] = len(lineage_table)
                lineage_table.append(L)
                lineage_tax.append([0] * 7)
            refs.append({"acc": acc, "taxid": t, "lin": lineage_index[key], "len": len(seq)})
            seqs.append(seq)
            org_counts[kind] = org_counts.get(kind, 0) + 1
        print(f"organelle references: {org_counts}", flush=True)

    # ---- text = $ref1$ref2$...$refN$ --------------------------------------------
    starts, pos = [], 1
    for s in seqs:
        starts.append(pos)
        pos += len(s) + 1
    text = ("$" + "$".join(seqs) + "$").encode("ascii")
    n = len(text)
    print(f"text length {n:,}", flush=True)

    sa = pydivsufsort.divsufsort(text)            # int32
    print("suffix array done", flush=True)
    t = np.frombuffer(text, dtype=np.uint8)
    prev = t[(sa.astype(np.int64) - 1) % n]          # BWT symbols
    code = np.full(n, 0, dtype=np.uint8)
    for ch, c in ((b"A", 0), (b"C", 1), (b"G", 2), (b"T", 3)):
        code[prev == ch[0]] = c
    is_dollar = prev == ord("$")
    dollar_rows = np.nonzero(is_dollar)[0].astype(np.int64)
    dollar_sa = sa[dollar_rows].astype(np.int64)

    counts = {ch: int((t == ord(ch)).sum()) for ch in "$ACGT"}
    C = [counts["$"], counts["$"] + counts["A"], counts["$"] + counts["A"] + counts["C"],
         counts["$"] + counts["A"] + counts["C"] + counts["G"]]

    # pack 16 symbols per uint32, symbol k at bits 2k..2k+1
    pad = (-n) % 16
    c = np.concatenate([code, np.zeros(pad, dtype=np.uint8)]).astype(np.uint32).reshape(-1, 16)
    packed = np.zeros(c.shape[0], dtype=np.uint32)
    for k in range(16):
        packed |= c[:, k] << np.uint32(2 * k)

    samples = sa[::SA_RATE].astype(np.int32)

    isa = np.empty(n, dtype=np.int32)
    isa[sa] = np.arange(n, dtype=np.int32)
    end_rows = [int(isa[s + r["len"]]) for s, r in zip(starts, refs)]   # row of the '$' after each ref

    # ---- self-test: random substrings must be found at their true position -------
    rng = np.random.default_rng(1)
    bwt_ch = prev
    occ_cache = {}

    def occ(ch, i):
        return int((bwt_ch[:i] == ch).sum())

    for _ in range(3):
        r = int(rng.integers(len(refs)))
        st = starts[r] + int(rng.integers(0, refs[r]["len"] - 40))
        pat = text[st:st + 30]
        lo, hi = 0, n
        for ch in reversed(pat):
            base = {65: 0, 67: 1, 71: 2, 84: 3}[ch]
            lo, hi = C[base] + occ(ch, lo), C[base] + occ(ch, hi)
        assert hi > lo and st in set(int(x) for x in sa[lo:hi]), "self-test failed"
    print("self-test passed", flush=True)

    # ---- write ----------------------------------------------------------------------
    files = {
        "bwt": write_chunks(out, "bwt", b64gz(packed.tobytes())),
        "sa": write_chunks(out, "sa", b64gz(samples.tobytes())),
    }
    with open(os.path.join(out, "dollar.txt"), "w") as fh:
        fh.write(b64gz(np.stack([dollar_rows, dollar_sa]).astype(np.int32).T.copy().tobytes()))
    meta = {
        "acc": [r["acc"] for r in refs], "taxid": [r["taxid"] for r in refs],
        "start": starts, "len": [r["len"] for r in refs], "endRow": end_rows,
        "lin": [r["lin"] for r in refs], "lineages": lineage_table, "ranks": ranks,
        **({"lineageTaxids": lineage_tax} if any(any(x) for x in lineage_tax) else {}),
    }
    with open(os.path.join(out, "refs.json.gz.txt"), "w") as fh:
        fh.write(base64.b64encode(gzip.compress(json.dumps(meta, separators=(",", ":")).encode(), 9, mtime=0)).decode())
    dl_dir = os.path.dirname(custom.split(":")[0]) if custom else src
    dl = open(os.path.join(dl_dir, "download_date.txt")).read().strip() if os.path.exists(os.path.join(dl_dir, "download_date.txt")) else ""
    manifest = {
        "format": "ampliconflow-kaiju16s-fmi-1", "n": n, "C": C, "saRate": SA_RATE,
        "nRefs": len(refs), "nLineages": len(lineage_table), "files": files,
        "dollar": "dollar.txt", "refs": "refs.json.gz.txt",
        "source": (opts.get("source", "custom reference set") if custom else
                   "NCBI RefSeq Targeted Loci 16S rRNA (Bacteria + Archaea) with NCBI taxonomy" if marker == "16S"
                   else "NCBI RefSeq Targeted Loci " + ", ".join(loci) + " with NCBI taxonomy")
                  + ("; chloroplast 16S and mitochondrial SSU rRNA from NCBI RefSeq organelle genomes" if org_counts else ""),
        "nBacterialRefs": n_bact, "organelles": org_counts,
        "marker": marker, "ranks": ranks, **({"cutoffs": cutoffs} if cutoffs else {}),
        **({"cutoffNote": opts["note"]} if "note" in opts else {}),
        "downloaded": dl, "built": datetime.date.today().isoformat(),
    }
    with open(os.path.join(out, "manifest.json"), "w") as fh:
        json.dump(manifest, fh, indent=1)
    total = sum(os.path.getsize(os.path.join(out, f)) for f in os.listdir(out))
    print(f"wrote {out}: {total / 1e6:.1f} MB", flush=True)


if __name__ == "__main__":
    main()
