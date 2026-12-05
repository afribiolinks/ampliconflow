#!/usr/bin/env python3
"""Build the consolidated ampliconflow HTML report.

All figures are generated with matplotlib and embedded as base64 data URIs so
the report is a single self-contained file.
"""
from __future__ import annotations

import argparse
import base64
import glob
import html
import io
import json
import math
import os
import sys
from collections import OrderedDict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RANKS = ["kingdom", "phylum", "class", "order", "family", "genus", "species"]
CSS = """
:root { --ink:#1b2733; --muted:#5b6b7c; --line:#dde3ea; --accent:#2b6cb0; --bg:#f7f9fc; }
* { box-sizing: border-box; }
body { font-family: -apple-system, "Segoe UI", Helvetica, Arial, sans-serif;
       color: var(--ink); background:#fff; margin:0; }
header { background: linear-gradient(135deg,#1a365d,#2b6cb0); color:#fff; padding:28px 34px; }
header h1 { margin:0 0 6px; font-size:26px; letter-spacing:.3px; }
header p { margin:0; opacity:.85; font-size:13px; }
main { padding:26px 34px; max-width:1180px; }
section { background:var(--bg); border:1px solid var(--line); border-radius:10px;
         padding:20px 22px; margin-bottom:22px; }
h2 { margin:0 0 12px; font-size:18px; color:var(--accent); }
h3 { margin:16px 0 8px; font-size:14px; }
table { border-collapse:collapse; width:100%; font-size:12.5px; background:#fff; }
th, td { border:1px solid var(--line); padding:6px 9px; text-align:left; }
th { background:#eef2f7; font-weight:600; }
tr:nth-child(even) td { background:#fbfcfe; }
img { max-width:100%; border:1px solid var(--line); border-radius:6px; background:#fff; }
.kv { display:grid; grid-template-columns:220px 1fr; gap:4px 14px; font-size:13px; }
.kv b { color:var(--muted); font-weight:500; }
.note { color:var(--muted); font-size:12px; }
.scroll { overflow-x:auto; }
code { background:#eef2f7; padding:1px 5px; border-radius:4px; font-size:12px; }
.grid2 { display:grid; grid-template-columns:1fr 1fr; gap:18px; }
@media (max-width:900px){ .grid2{grid-template-columns:1fr;} }
footer { padding:14px 34px; color:var(--muted); font-size:11.5px; border-top:1px solid var(--line); }
"""


def read_tsv(path):
    if not path or not os.path.exists(path):
        return [], []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip() and not ln.startswith("#")]
    return header, rows


def read_wide(path):
    hdr, rows = read_tsv(path)
    if not hdr:
        return [], OrderedDict()
    samples = hdr[1:]
    data = OrderedDict()
    for r in rows:
        if not r or r[0].startswith("#"):
            continue
        try:
            data[r[0]] = [int(float(x)) for x in r[1:]]
        except ValueError:
            continue
    return samples, data


def fig_to_uri(fig):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=130, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()


def png_uri(path):
    if not path or not os.path.exists(path):
        return None
    with open(path, "rb") as fh:
        return "data:image/png;base64," + base64.b64encode(fh.read()).decode()


def esc(v):
    """HTML-escape anything that came from user input (sample names, metadata, taxa)."""
    return html.escape("" if v is None else str(v), quote=True)


def html_table(header, rows, max_rows=25, cls=""):
    if not header:
        return "<p class='note'>not available</p>"
    out = ["<div class='scroll'><table class='%s'><thead><tr>" % esc(cls)]
    out += ["<th>%s</th>" % esc(h) for h in header]
    out.append("</tr></thead><tbody>")
    for r in rows[:max_rows]:
        out.append("<tr>" + "".join("<td>%s</td>" % esc(v) for v in r) + "</tr>")
    out.append("</tbody></table></div>")
    if len(rows) > max_rows:
        out.append("<p class='note'>… %d more rows in the corresponding output file</p>"
                   % (len(rows) - max_rows))
    return "".join(out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--merged-counts")
    p.add_argument("--final-counts")
    p.add_argument("--final-seqs")
    p.add_argument("--taxonomy")
    p.add_argument("--decontam-stats")
    p.add_argument("--diversity-glob", default="diversity_*.png")
    p.add_argument("--ancombc2")
    p.add_argument("--multiqc")
    p.add_argument("--metadata")
    p.add_argument("--finalize-log")
    p.add_argument("--params-b64")
    p.add_argument("--out-html", default="ampliconflow_report.html")
    p.add_argument("--out-summary", default="report_summary.tsv")
    args = p.parse_args()

    params = {}
    if args.params_b64:
        try:
            params = json.loads(base64.b64decode(args.params_b64).decode("utf-8"))
        except Exception:
            params = {}

    parts = []
    parts.append("<header><h1>ampliconflow — amplicon metagenomics report</h1>"
                 "<p>16S / ITS ASV pipeline · Illumina &amp; long reads · generated %s</p></header><main>"
                 % __import__("datetime").datetime.now().strftime("%Y-%m-%d %H:%M"))

    # ---- 1. run parameters -----------------------------------------------
    parts.append("<section><h2>Run configuration</h2><div class='kv'>")
    for k in sorted(params):
        v = params[k]
        if v in (None, ""):
            continue
        parts.append("<b>%s</b><span><code>%s</code></span>" % (esc(k), esc(v)))
    parts.append("</div></section>")

    # ---- 2. table statistics ---------------------------------------------
    msamples, mdata = read_wide(args.merged_counts)
    fsamples, fdata = read_wide(args.final_counts)

    tot_merged = sum(sum(v) for v in mdata.values()) if mdata else 0
    tot_final = sum(sum(v) for v in fdata.values()) if fdata else 0
    stats = [
        ("ASVs (before contamination/control filtering)", len(mdata)),
        ("ASVs (final)", len(fdata)),
        ("Samples (before filtering)", len(msamples)),
        ("Samples (final)", len(fsamples)),
        ("Reads (merged ASV table)", tot_merged),
        ("Reads (final table)", tot_final),
        ("Read retention", "%.1f%%" % (100 * tot_final / tot_merged if tot_merged else 0)),
    ]
    parts.append("<section><h2>ASV table statistics</h2>"
                 + html_table(["metric", "value"], [[k, v] for k, v in stats]) + "</section>")

    # funnel figure
    if mdata or fdata:
        fig, ax = plt.subplots(figsize=(7, 3.6))
        labels, vals = [], []
        if mdata:
            labels += ["ASVs (pre-filter)", "Reads (pre-filter)"]
            vals += [len(mdata), tot_merged]
        if fdata:
            labels += ["ASVs (final)", "Reads (final)"]
            vals += [len(fdata), tot_final]
        ax.barh(range(len(vals)), vals, color=["#2b6cb0", "#63b3ed", "#2c7a7b", "#68d391"][: len(vals)])
        ax.set_yticks(range(len(vals)))
        ax.set_yticklabels(labels)
        ax.set_xlabel("count")
        ax.set_xscale("symlog")
        ax.set_title("Read and ASV retention")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        parts.append("<section><h2>Retention</h2><img src='%s'></section>" % fig_to_uri(fig))

    # ---- 3. per-sample depth ---------------------------------------------
    if fdata and fsamples:
        tots = [sum(fdata[i][j] for i in fdata) for j in range(len(fsamples))]
        order = sorted(range(len(fsamples)), key=lambda j: -tots[j])
        fig, ax = plt.subplots(figsize=(max(7, 0.28 * len(fsamples)), 3.8))
        ax.bar(range(len(fsamples)), [tots[j] for j in order], color="#2b6cb0")
        ax.set_xticks(range(len(fsamples)))
        ax.set_xticklabels([fsamples[j] for j in order], rotation=90, fontsize=8)
        ax.set_ylabel("reads")
        ax.set_title("Reads per sample (final table)")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        rows = [[fsamples[j], tots[j], sum(1 for i in fdata if fdata[i][j] > 0)] for j in order]
        parts.append("<section><h2>Sequencing depth</h2><img src='%s'><h3>Per-sample counts</h3>%s</section>"
                     % (fig_to_uri(fig), html_table(["sample", "total reads", "ASVs"], rows)))

    # ---- 4. taxonomic composition -----------------------------------------
    tax = {}
    hdr, trows = read_tsv(args.taxonomy)
    if hdr:
        idx = {c: i for i, c in enumerate(hdr)}
        for r in trows:
            tax[r[0]] = [r[idx[c]] if c in idx and idx[c] < len(r) else "" for c in RANKS]

    def rank_table(rank_i, top_n=15):
        agg = OrderedDict()
        for i, v in fdata.items():
            t = tax.get(i, [""] * 7)
            label = " ".join(x for x in t[: rank_i + 1] if x) or "Unassigned"
            if label not in agg:
                agg[label] = [0] * len(fsamples)
            for j in range(len(fsamples)):
                agg[label][j] += v[j]
        top = sorted(agg, key=lambda x: -sum(agg[x]))[:top_n]
        other = [sum(agg[x][j] for x in agg if x not in top) for j in range(len(fsamples))]
        return top, agg, other

    if fdata and fsamples and tax:
        for rank_i, rank in [(1, "phylum"), (5, "genus")]:
            top, agg, other = rank_table(rank_i)
            mat = [[agg[x][j] for j in range(len(fsamples))] for x in top]
            tots = [sum(agg[x][j] for x in agg) for j in range(len(fsamples))]
            rel = [[mat[i][j] / tots[j] * 100 if tots[j] else 0
                    for j in range(len(fsamples))]
                   for i in range(len(top))]
            other_rel = [other[j] / tots[j] * 100 if tots[j] else 0 for j in range(len(fsamples))]
            fig, ax = plt.subplots(figsize=(max(7, 0.3 * len(fsamples)), 4.6))
            bottom = [0.0] * len(fsamples)
            cmap = plt.get_cmap("tab20")
            for i, label in enumerate(top):
                vals = [rel[i][j] for j in range(len(fsamples))]
                ax.bar(range(len(fsamples)), vals, bottom=bottom, label=label,
                       color=cmap(i % 20), edgecolor="white", linewidth=0.4)
                bottom = [b + v for b, v in zip(bottom, vals)]
            ax.bar(range(len(fsamples)), other_rel, bottom=bottom, label="Other",
                   color="#d8dee5", edgecolor="white", linewidth=0.4)
            ax.set_xticks(range(len(fsamples)))
            ax.set_xticklabels(fsamples, rotation=90, fontsize=8)
            ax.set_ylabel("% relative abundance")
            ax.set_title("Composition at %s level (top %d)" % (rank, len(top)))
            ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8, frameon=False)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
            parts.append("<section><h2>Taxonomic composition — %s</h2><img src='%s'></section>"
                         % (rank, fig_to_uri(fig)))

    # ---- 5. contamination --------------------------------------------------
    de_txt = ""
    if args.decontam_stats and os.path.exists(args.decontam_stats):
        with open(args.decontam_stats) as fh:
            de_txt = fh.read()
    parts.append("<section><h2>Contamination screening (decontam)</h2><pre style='font-size:12.5px;"
                 "white-space:pre-wrap;background:#fff;border:1px solid var(--line);"
                 "padding:12px;border-radius:6px;'>%s</pre></section>"
                 % esc(de_txt or "decontam output not available."))

    if args.finalize_log and os.path.exists(args.finalize_log):
        with open(args.finalize_log) as fh:
            parts.append("<section><h2>Final table filters</h2><pre style='font-size:12.5px;"
                         "white-space:pre-wrap;background:#fff;border:1px solid var(--line);"
                         "padding:12px;border-radius:6px;'>%s</pre></section>" % esc(fh.read()))

    # ---- 6. diversity figures --------------------------------------------
    figs = sorted(glob.glob(args.diversity_glob))
    if figs:
        parts.append("<section><h2>Diversity</h2><div class='grid2'>")
        for f in figs:
            uri = png_uri(f)
            if uri:
                parts.append("<figure style='margin:0'><img src='%s'><figcaption class='note'>%s"
                             "</figcaption></figure>" % (uri, esc(os.path.basename(f))))
        parts.append("</div></section>")

    # ---- 7. differential abundance ---------------------------------------
    da_hdr, da_rows = read_tsv(args.ancombc2)
    if da_hdr and da_rows:
        keep = [c for c in ("taxon", "phylum", "genus", "species", "term", "log_fold_change",
                            "se", "q_value", "significant") if c in da_hdr]
        ki = [da_hdr.index(c) for c in keep]
        si = da_hdr.index("significant") if "significant" in da_hdr else None
        qi = da_hdr.index("q_value") if "q_value" in da_hdr else None

        def qkey(r):
            try:
                return float(r[qi]) if qi is not None and r[qi] not in ("", "NA") else 2.0
            except ValueError:
                return 2.0
        ordered = sorted(da_rows, key=lambda r: (not (si is not None and r[si] == "TRUE"), qkey(r)))
        n_sig = sum(1 for r in da_rows if si is not None and r[si] == "TRUE")
        shown = [[r[i] if i < len(r) else "" for i in ki] for r in ordered]
        parts.append("<section><h2>Differential abundance (ANCOM-BC2)</h2>"
                     "<p class='note'>%d significant taxon-term pairs (q &lt; 0.05). Fold changes are "
                     "bias-corrected natural-log ratios.</p>%s</section>"
                     % (n_sig, html_table(keep, shown)))
    elif da_hdr:
        parts.append("<section><h2>Differential abundance (ANCOM-BC2)</h2>"
                     "<p class='note'>Not run — enable with <code>--run_diffabund true "
                     "--da_formula '~ variable'</code>.</p></section>")

    # ---- 8. metadata -------------------------------------------------------
    mhdr, mrows = read_tsv(args.metadata)
    if mhdr:
        parts.append("<section><h2>Sample metadata</h2>%s</section>"
                     % html_table(mhdr, mrows, max_rows=40))

    # ---- 9. multiqc link --------------------------------------------------
    if args.multiqc and os.path.exists(args.multiqc) and os.path.basename(args.multiqc) != "NO_FILE":
        parts.append("<section><h2>Raw-read QC (MultiQC)</h2>"
                     "<p class='note'>The full MultiQC report is published alongside this file: "
                     "<code>multiqc_fastq/%s</code></p></section>" % esc(os.path.basename(args.multiqc)))

    parts.append("</main><footer>Generated by ampliconflow · MIT licence · "
                 "cite the underlying tools (DADA2, cutadapt, vsearch, decontam, "
                 "ANCOM-BC2, phyloseq, vegan, MAFFT, FastTree, MultiQC) and the "
                 "reference databases used.</footer>")

    html = ("<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>"
            "<meta name='viewport' content='width=device-width,initial-scale=1'>"
            "<title>ampliconflow report</title><style>%s</style></head><body>%s</body></html>"
            % (CSS, "".join(parts)))
    with open(args.out_html, "w") as fh:
        fh.write(html)

    with open(args.out_summary, "w") as fh:
        fh.write("metric\tvalue\n")
        for k, v in stats:
            fh.write("%s\t%s\n" % (k, v))
        fh.write("diversity_figures\t%d\n" % len(figs))
        fh.write("report_html\t%s\n" % os.path.basename(args.out_html))

    with open("versions.yml", "w") as fh:
        fh.write("AMPFLOW_REPORT:\n  python: %s\n  matplotlib: %s\n"
                 % (sys.version.split()[0], matplotlib.__version__))


if __name__ == "__main__":
    main()