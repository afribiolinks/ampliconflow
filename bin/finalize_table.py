#!/usr/bin/env python3
"""Finalize the ASV table: apply contamination/control filters and emit the
deliverable tables.

Inputs are the merged/chimera-filtered ASV table, the taxonomy assignment, the
decontam flags, and the sample metadata. Outputs:

  asv_seqs_final.fasta     representative sequences (post-filter)
  asv_table_final.tsv      wide integer counts, rows = ASV
  asv_table_relative.tsv  wide relative abundances (rows sum to 1 per sample)
  asv_table_full.tsv      sequence + taxonomy + flags + counts in one table
  taxon_tables/*.tsv       counts aggregated at each rank
  sample_summary.tsv      per-sample depth, richness, shannon
  asv_table.biom          BIOM 1.0 (JSON) — import into QIIME 2 with BIOMV100Format
  organelle_asvs.tsv      chloroplast / mitochondria ASVs (removed unless --remove-organelles false)
  krona/<sample>.krona.tsv  counts + lineage per sample for ktImportText (Krona)
  finalization_report.txt human-readable summary of what was removed
"""
from __future__ import annotations

import argparse
import datetime
import json
import sys
from collections import OrderedDict

RANKS = ["kingdom", "phylum", "class", "order", "family", "genus", "species"]


def read_fasta(path):
    out, name, buf = OrderedDict(), None, []
    opener = open
    with opener(path) as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line.strip())
    if name is not None:
        out[name] = "".join(buf)
    return out


def read_tsv(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    return header, rows


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--seqs", required=True)
    p.add_argument("--counts", required=True)
    p.add_argument("--taxonomy", required=True)
    p.add_argument("--contaminants", default=None)
    p.add_argument("--metadata", default=None)
    p.add_argument("--remove-contaminants", default="false")
    p.add_argument("--remove-organelles", default="true")
    p.add_argument("--exclude-controls", default="false")
    p.add_argument("--out-dir", default=".")
    args = p.parse_args(argv)

    rm_cont = str(args.remove_contaminants).lower() in {"true", "t", "1", "yes"}
    rm_org = str(args.remove_organelles).lower() in {"true", "t", "1", "yes"}
    ex_ctrl = str(args.exclude_controls).lower() in {"true", "t", "1", "yes"}

    seqs = read_fasta(args.seqs)
    chdr, crows = read_tsv(args.counts)
    samples = chdr[1:]
    counts = OrderedDict()
    for r in crows:
        counts[r[0]] = [int(float(x)) for x in r[1:]]

    # taxonomy
    tax = {}
    try:
        thdr, trows = read_tsv(args.taxonomy)
        idx = {c: i for i, c in enumerate(thdr)}
        for r in trows:
            vals = []
            for c in RANKS:
                j = idx.get(c)
                vals.append(r[j] if j is not None and j < len(r) else "")
            tax[r[0]] = vals
    except FileNotFoundError:
        pass

    # contaminant flags
    cont = {}
    if args.contaminants:
        try:
            dhdr, drows = read_tsv(args.contaminants)
            di = {c: i for i, c in enumerate(dhdr)}
            flag_col = di.get("contaminant")
            if flag_col is None:
                flag_col = len(dhdr) - 1
            for r in drows:
                if r[0].startswith("#"):
                    continue
                cont[r[0]] = (r[flag_col].strip().lower() == "yes")
        except FileNotFoundError:
            pass

    # controls from the PREPARE_METADATA table (control_type = negative | positive | '')
    control_samples = set()
    if args.metadata:
        try:
            mhdr, mrows = read_tsv(args.metadata)
            if "control_type" in mhdr:
                ci = mhdr.index("control_type")
                in_table = set(samples)
                for r in mrows:
                    if r and r[0] in in_table and ci < len(r) and r[ci].strip().lower() in ("negative", "positive"):
                        control_samples.add(r[0])
        except FileNotFoundError:
            pass

    # ---- filters ----------------------------------------------------------
    # chloroplast / mitochondria: 16S primers also amplify organelle rRNA (plant material,
    # host cells). SILVA labels them order "Chloroplast" / family "Mitochondria"; RDP and
    # other databases use similar names at some rank.
    def organelle(i):
        for x in tax.get(i, []):
            v = x.strip().lower()
            if v in ("chloroplast", "mitochondria", "chloroplasts", "mitochondrion") or v.startswith(("chloroplast", "mitochondri")):
                return "chloroplast" if v.startswith("chloroplast") else "mitochondria"
        return None
    organelle_ids = OrderedDict((i, organelle(i)) for i in counts if organelle(i))
    with open("organelle_asvs.tsv", "w") as fh:
        fh.write("asv_id\tkind\ttotal_counts\tremoved\n")
        for i, kind in organelle_ids.items():
            fh.write("%s\t%s\t%d\t%s\n" % (i, kind, sum(counts[i]), "yes" if rm_org else "no"))
    dropped_org = [i for i in organelle_ids if rm_org]
    dropped_contam = [i for i in counts if rm_cont and cont.get(i, False) and i not in dropped_org]
    kept_ids = [i for i in counts if not (rm_cont and cont.get(i, False)) and not (rm_org and i in organelle_ids)]
    kept_samples = [s for s in samples if not (ex_ctrl and s in control_samples)]
    dropped_samples = [s for s in samples if ex_ctrl and s in control_samples]

    si = [samples.index(s) for s in kept_samples]
    empty_ids = [i for i in kept_ids if sum(counts[i][j] for j in si) == 0]
    kept_ids = [i for i in kept_ids if sum(counts[i][j] for j in si) > 0]

    # ---- outputs ----------------------------------------------------------
    with open("asv_seqs_final.fasta", "w") as fh:
        for i in kept_ids:
            s = seqs.get(i, "")
            fh.write(">%s\n" % i)
            for j in range(0, len(s), 80):
                fh.write(s[j : j + 80] + "\n")

    with open("asv_table_final.tsv", "w") as fh:
        fh.write("asv_id\t" + "\t".join(kept_samples) + "\n")
        for i in kept_ids:
            fh.write(i + "\t" + "\t".join(str(counts[i][j]) for j in si) + "\n")

    with open("asv_table_relative.tsv", "w") as fh:
        fh.write("asv_id\t" + "\t".join(kept_samples) + "\n")
        for i in kept_ids:
            v = [counts[i][j] for j in si]
            t = sum(v) or 1
            fh.write(i + "\t" + "\t".join("%.6f" % (x / t) for x in v) + "\n")

    def tax_str(i):
        t = tax.get(i, [""] * 7)
        return ";".join(x for x in t[:6] if x) or "Unassigned"

    with open("asv_table_full.tsv", "w") as fh:
        fh.write("asv_id\tsequence\t" + "\t".join(RANKS) +
                 "\ttaxonomy\tcontaminant\ttotal_counts\t" + "\t".join(kept_samples) + "\n")
        for i in kept_ids:
            t = tax.get(i, [""] * 7)
            fh.write("\t".join([
                i, seqs.get(i, ""), *[t[k] for k in range(7)], tax_str(i),
                "yes" if cont.get(i, False) else "no",
                str(sum(counts[i][j] for j in si)),
                *[str(counts[i][j]) for j in si]]) + "\n")

    # ---- per-rank aggregation --------------------------------------------
    import os
    os.makedirs("taxon_tables", exist_ok=True)
    for level in range(1, 6):  # phylum..genus
        rank = RANKS[level]
        agg = OrderedDict()
        for i in kept_ids:
            t = tax.get(i, [""] * 7)
            label = " ".join(x for x in t[: level + 1] if x) or "Unassigned"
            agg.setdefault(label, [0] * len(si))
            for k, j in enumerate(si):
                agg[label][k] += counts[i][j]
        with open("taxon_tables/%s_counts.tsv" % rank, "w") as fh:
            fh.write("%s\t" % rank + "\t".join(kept_samples) + "\n")
            for lab in sorted(agg, key=lambda x: -sum(agg[x])):
                fh.write(lab + "\t" + "\t".join(str(v) for v in agg[lab]) + "\n")

    # ---- Krona input (ktImportText): count, then the lineage, one file per sample
    os.makedirs("krona", exist_ok=True)
    for k, j in zip(kept_samples, si):
        agg = OrderedDict()
        for i in kept_ids:
            c = counts[i][j]
            if not c:
                continue
            t = tuple(x for x in tax.get(i, [""] * 7) if x) or ("Unassigned",)
            agg[t] = agg.get(t, 0) + c
        safe = "".join(ch if ch.isalnum() or ch in "-_." else "_" for ch in k)
        with open("krona/%s.krona.tsv" % safe, "w") as fh:
            for t, c in sorted(agg.items(), key=lambda kv: -kv[1]):
                fh.write("%d\t%s\n" % (c, "\t".join(t)))

    # ---- sample summary ---------------------------------------------------
    import math
    with open("sample_summary.tsv", "w") as fh:
        fh.write("sample\ttotal_counts\tn_asvs\tshannon\tsimpson\tcoverage_10\n")
        for k, j in zip(kept_samples, si):
            v = [counts[i][j] for i in kept_ids]
            tot = sum(v)
            pos = [x for x in v if x > 0]
            rel = [x / tot for x in pos]
            sh = abs(-sum(r * math.log(r) for r in rel)) if rel else 0.0
            si_ = sum(r * r for r in rel) if rel else 0.0
            cov10 = sum(sorted(v, reverse=True)[:10]) / tot if tot else 0.0
            fh.write("%s\t%d\t%d\t%.4f\t%.4f\t%.4f\n" % (k, tot, len(pos), sh, si_, cov10))

    # ---- BIOM 1.0 (JSON) --------------------------------------------------
    row_metadata = []
    for i in kept_ids:
        t = tax.get(i, [""] * 7)
        row_metadata.append({"id": i, "metadata": {"taxonomy": [x for x in t if x] or ["Unassigned"]}})
    col_metadata = [{"id": s, "metadata": None} for s in kept_samples]
    data = []
    for ri, i in enumerate(kept_ids):
        for ci_, j in enumerate(si):
            c = counts[i][j]
            if c:
                data.append([ri, ci_, c])
    biom = {
        "id": None,
        "format": "Biological Observation Matrix 1.0.0",
        "format_url": "http://biom-format.org",
        "type": "OTU table",
        "generated_by": "ampliconflow",
        "date": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "matrix_type": "sparse",
        "matrix_element_type": "int",
        "shape": [len(kept_ids), len(kept_samples)],
        "data": data,
        "rows": row_metadata,
        "columns": col_metadata,
    }
    with open("asv_table.biom", "w") as fh:
        json.dump(biom, fh)

    ctrl_list = ", ".join(sorted(control_samples)) if control_samples else "none"
    with open("finalization_report.txt", "w") as fh:
        fh.write("input ASVs      : %d\n" % len(counts))
        fh.write("input samples   : %d\n" % len(samples))
        fh.write("contaminants    : %d flagged, %d removed\n"
                % (sum(1 for v in cont.values() if v), len(dropped_contam)))
        n_cp = sum(1 for v in organelle_ids.values() if v == "chloroplast")
        fh.write("organelle ASVs  : %d chloroplast, %d mitochondria (%d reads), %s\n"
                % (n_cp, len(organelle_ids) - n_cp, sum(sum(counts[i]) for i in organelle_ids),
                   "removed" if rm_org else "kept (--remove_organelles false)"))
        fh.write("control samples : %d detected (%s), %d excluded\n"
                % (len(control_samples), ctrl_list, len(dropped_samples)))
        fh.write("empty ASVs      : %d removed after filtering\n" % len(empty_ids))
        fh.write("final ASVs      : %d\n" % len(kept_ids))
        fh.write("final samples   : %d\n" % len(kept_samples))
        fh.write("final reads     : %d\n" % sum(counts[i][j] for i in kept_ids for j in si))

    with open("versions.yml", "w") as fh:
        fh.write("FINALIZE_TABLE:\n  python: %s\n" % sys.version.split()[0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())