#!/usr/bin/env python3
"""Extract organelle small-subunit rRNA genes from NCBI RefSeq organelle genomes.

16S primers also amplify the 16S-like rRNA of chloroplasts (descended from
cyanobacteria) and of mitochondria (descended from alphaproteobacteria), for
example from plant material in feed or from host cells. Without these
sequences in the reference set, such reads are misnamed as Cyanobacteriota or
Pseudomonadota at low identity. SILVA labels them "Chloroplast" and
"Mitochondria"; this script collects the equivalent RefSeq genes so the
classifier can do the same.

Reads a RefSeq GenBank flat file (gzip) on stdin and writes tab-separated
lines:  kind  accession  taxid  organism  product  sequence
  kind = chloroplast   rRNA features whose product/gene is 16S (rrn16) in plastid genomes
  kind = mitochondria  small-subunit rRNA (12S / 18S / rns / rrnS / s-rRNA) in mitochondrial genomes

Usage:
  curl -s https://ftp.ncbi.nlm.nih.gov/refseq/release/plastid/plastid.1.genomic.gbff.gz \
    | python3 extract_organelle_rrna.py chloroplast > plastid.1.tsv
  curl -s https://ftp.ncbi.nlm.nih.gov/refseq/release/mitochondrion/mitochondrion.1.genomic.gbff.gz \
    | python3 extract_organelle_rrna.py mitochondria > mito.1.tsv
"""
import gzip
import re
import sys

KIND = sys.argv[1]
CP_RE = re.compile(r"\b(16S|rrn16|16S ribosomal RNA)\b", re.I)
MT_RE = re.compile(r"\b(12S|18S|rrn18|rns|rrnS|s-rRNA|small subunit ribosomal RNA|SSU)\b", re.I)
COMP = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")


def extract(loc, seq):
    loc = loc.replace("<", "").replace(">", "")
    comp = loc.startswith("complement(")
    if comp:
        loc = loc[len("complement("):-1]
    m = re.match(r"(join|order)\((.*)\)$", loc)
    parts = m.group(2).split(",") if m else [loc]
    out = []
    for p in parts:
        pc = p.startswith("complement(")
        p = p[len("complement("):-1] if pc else p
        if ":" in p:                      # part on another record
            return None
        a, _, b = p.partition("..")
        a, b = int(a), int(b or a)
        s = seq[a - 1:b]
        out.append(s.translate(COMP)[::-1] if pc else s)
    s = "".join(out)
    return s.translate(COMP)[::-1] if comp else s


def records(fh):
    acc = taxid = org = None
    feats, cur, in_feat, in_seq, seq = [], None, False, False, []
    for line in fh:
        if line.startswith("VERSION"):
            acc = line.split()[1]
        elif line.startswith("FEATURES"):
            in_feat = True
        elif line.startswith("ORIGIN"):
            in_feat, in_seq = False, True
        elif line.startswith("//"):
            yield acc, taxid, org, feats, "".join(seq).upper()
            acc = taxid = org = None
            feats, cur, in_feat, in_seq, seq = [], None, False, False, []
        elif in_seq:
            seq.append("".join(line.split()[1:]))
        elif in_feat:
            key = line[5:21].strip()
            body = line[21:].rstrip("\n")
            if key:
                cur = {"key": key, "loc": body.strip(), "q": {}, "last": None}
                feats.append(cur)
            elif cur is not None:
                b = body.strip()
                if b.startswith("/"):
                    k, _, v = b[1:].partition("=")
                    cur["q"][k] = v.strip('"')
                    cur["last"] = k
                    if cur["key"] == "source" and k == "db_xref" and v.startswith('"taxon:'):
                        taxid = int(v.strip('"').split(":")[1])
                    if cur["key"] == "source" and k == "organism":
                        org = v.strip('"')
                elif cur["last"]:
                    cur["q"][cur["last"]] += (" " if cur["last"] not in ("translation",) else "") + b.strip('"')
                else:
                    cur["loc"] += b               # location continued on the next line


def main():
    pat = CP_RE if KIND == "chloroplast" else MT_RE
    fh = gzip.open(sys.stdin.buffer, "rt")
    n = kept = 0
    for acc, taxid, org, feats, seq in records(fh):
        n += 1
        for f in feats:
            if f["key"] != "rRNA":
                continue
            label = f["q"].get("product", "") + " " + f["q"].get("gene", "")
            if not pat.search(label) or re.search(r"\b(23S|16S rRNA large|large subunit|rnl|rrnL|l-rRNA|5S|4\.5S|28S|26S|5\.8S)\b", label, re.I):
                continue
            if KIND == "mitochondria" and re.search(r"\b16S\b", label) and not re.search(r"small", label, re.I):
                continue                      # animal mitochondrial 16S is the LARGE subunit
            s = extract(f["loc"], seq)
            if not s or len(s) < 500:
                continue
            print(KIND, acc, taxid, org, label.strip(), s, sep="\t")
            kept += 1
            break                             # one copy per genome (plastids carry two in the inverted repeat)
    print(f"{KIND}: {n} genomes, {kept} genes", file=sys.stderr)


if __name__ == "__main__":
    main()
