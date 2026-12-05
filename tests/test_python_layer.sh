#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Unit tests for the pure-Python stages of ampliconflow. These run without
# Nextflow, R, or any of the bioinformatics tools, so they work in a plain
# python:3-slim + matplotlib CI container.
# ---------------------------------------------------------------------------
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TD="$(pwd)/.pylayer_tmp_$$"
mkdir -p "$TD"
trap 'rm -rf "$TD"' EXIT
cd "$TD"

PY=python3
DB="$ROOT/assets/test_data/db/mock_16s_train.fa.gz"
READS="$ROOT/assets/test_data/reads/illumina"
F=CCTACGGGAGGCAGCAG
R=GACTACAGGGTATCTAATCC

echo ">> 0. prepare_metadata.py (sanitising, control normalisation, samplesheet precedence)"
printf 'Sample ID\tcondition\tbatch nr\tcontrol_type\nSAMPLE A\ttreated\t1\t\nBLANK01\tblank\t1\tBlank\nOTHER\tx\t2\t\n' > user_meta.tsv
INFO=$(printf 'sample\tplatform\tcontrol_type\nSAMPLE_A\tillumina\t\nBLANK01\tillumina\t\nMOCK01\tillumina\tpositive\n' | base64 | tr -d '\n')
$PY "$ROOT/bin/prepare_metadata.py" --metadata user_meta.tsv --sample-info-b64 "$INFO" --out prep.tsv --report prep.txt
head -1 prep.tsv | grep -q $'^sample\tplatform\tcontrol_type\tcondition\tbatch_nr$' || { echo "bad header"; cat prep.tsv; exit 1; }
grep -q $'^SAMPLE_A\tillumina\t\ttreated\t1$' prep.tsv || { echo "id sanitising failed"; cat prep.tsv; exit 1; }
grep -q $'^BLANK01\tillumina\tnegative\t' prep.tsv || { echo "control normalisation failed"; exit 1; }
grep -q $'^MOCK01\tillumina\tpositive\t\t$' prep.tsv || { echo "missing-sample row failed"; exit 1; }
grep -q 'OTHER' prep.txt && ! grep -q '^OTHER' prep.tsv
printf 'nomatch\tc\nZZZ\t1\n' > bad_meta.tsv
if $PY "$ROOT/bin/prepare_metadata.py" --metadata bad_meta.tsv --sample-info-b64 "$INFO" --out x.tsv --report x.txt 2>/dev/null; then
    echo "non-matching metadata should fail"; exit 1
fi
: > NO_FILE
$PY "$ROOT/bin/prepare_metadata.py" --metadata NO_FILE --sample-info-b64 "$INFO" --out prep2.tsv --report prep2.txt
[ "$(wc -l < prep2.tsv)" -eq 4 ]

echo ">> 1. emulate a DADA2 branch output from the synthetic reads"
$PY "$ROOT/tests/pylayer_simulate_branch.py" "$READS" "$F" "$R" illumina "$DB"
test -s illumina_asv_seqs.fasta
test -s illumina_asv_counts.tsv

echo ">> 2. merge_asv_tables.py"
$PY "$ROOT/bin/merge_asv_tables.py" \
    --seq-glob 'illumina_asv_seqs.fasta' --count-glob 'illumina_asv_counts.tsv' \
    --out-seqs asv_seqs.fasta --out-wide asv_counts_wide.tsv \
    --out-long asv_counts_long.tsv --out-summary asv_table_summary.tsv \
    --out-report merge_report.txt
grep -q '^asv_id' asv_counts_wide.tsv
N_ASV=$(($(wc -l < asv_counts_wide.tsv) - 1))
[ "$N_ASV" -gt 0 ] || { echo "no ASVs"; exit 1; }
echo "   $N_ASV ASVs"

echo ">> 3. content-hash ids are stable and 12+3 hex chars"
awk 'NR>1{print $1}' asv_counts_wide.tsv | grep -Ev '^asv_[0-9a-f]{12}$' && { echo "bad ids"; exit 1; } || true

echo ">> 3b. merge fails loudly when no branch produced ASVs"
mkdir -p empty_in && printf 'asv_id\tsample\tcount\n' > empty_in/x_asv_counts.tsv && : > empty_in/x_asv_seqs.fasta
if $PY "$ROOT/bin/merge_asv_tables.py" --seq-glob 'empty_in/*_asv_seqs.fasta' --count-glob 'empty_in/*_asv_counts.tsv' \
       --out-seqs e.fa --out-wide e.tsv --out-long el.tsv --out-summary es.tsv --out-report er.txt 2>/dev/null; then
    echo "empty merge should fail"; exit 1
fi

echo ">> 4. filter_chimeras.py (pass-through keep-list)"
awk 'NR>1{print $1}' asv_counts_wide.tsv > nonchimeras.txt
$PY "$ROOT/bin/filter_chimeras.py" --seqs asv_seqs.fasta --counts asv_counts_wide.tsv \
    --keep nonchimeras.txt --remove true \
    --out-seqs asv_seqs2.fasta --out-counts asv_counts2.tsv --out-flagged chimera_flagged.tsv
awk 'NR>1{print $1}' asv_counts_wide.tsv > ids_before.txt
awk 'NR>1{print $1}' asv_counts2.tsv  > ids_after.txt
if ! diff ids_before.txt ids_after.txt >/dev/null; then
    echo "filter_chimeras pass-through changed the table"; exit 1
fi

echo ">> 5. filter_chimeras.py (removal path)"
head -2 nonchimeras.txt | tail -1 > drop.txt
grep -v -x -f drop.txt nonchimeras.txt > keep_rest.txt
$PY "$ROOT/bin/filter_chimeras.py" --seqs asv_seqs.fasta --counts asv_counts_wide.tsv \
    --keep keep_rest.txt --remove true \
    --out-seqs asv_seqs3.fasta --out-counts asv_counts3.tsv --out-flagged chimera_flagged2.tsv
[ "$(($(wc -l < asv_counts3.tsv) - 1))" -eq "$((N_ASV - 1))" ]

echo ">> 6. taxonomy parsers (sintax + blast LCA)"
printf 'asv_001\td:Bacteria,k:Bacteria,p:Firmicutes,c:Bacilli,o:Lactobacillales,f:Streptococcaceae,g:Streptococcus,s:Streptococcus mutats\n' > sintax_raw.tsv
$PY "$ROOT/bin/parse_taxonomy_output.py" --raw sintax_raw.tsv --out tax_sintax.tsv --method sintax
grep -q 'Streptococcus mutats' tax_sintax.tsv
printf '>ref1 Bacteria; Firmicutes; Bacilli; Lactobacillales; Streptococcaceae; Streptococcus; Streptococcus mutans\nACGTACGTAC\n>ref3 Bacteria; Firmicutes; Bacilli; Lactobacillales; Lactobacillaceae; Lactobacillus; Lactobacillus acidophilus\nGGGGACGTAC\n' > testref.fa
printf 'asv_01\tref1\t99.1\t10\t0\t0\t1\t10\t1\t10\t0\t300\nasv_01\tref3\t98.5\t10\t0\t0\t1\t10\t1\t10\t0\t300\n' > blast6out.tsv
$PY "$ROOT/bin/parse_taxonomy_output.py" --raw blast6out.tsv --ref testref.fa --out tax_lca.tsv --method blast_lca
# consensus must stop at order (families differ 1:1, below --min-consensus 0.51)
awk -F'\t' 'NR==2 && $5=="Lactobacillales" && $6==""{found=1} END{exit !found}' tax_lca.tsv
# DADA2-trainset labels (lineage is the whole header) + SINTAX labels + ASVs without hits
printf 'asv_01\tBacteria;Firmicutes;Bacilli;Lactobacillales;Streptococcaceae;Streptococcus;\t99\t1\t0\t0\t1\t1\t1\t1\t0\t1\nasv_02\tX9;tax=d:Bacteria,p:Proteobacteria,g:Escherichia\t99\t1\t0\t0\t1\t1\t1\t1\t0\t1\n' > b6_formats.tsv
printf '>asv_01\nA\n>asv_02\nA\n>asv_03\nA\n' > three.fa
$PY "$ROOT/bin/parse_taxonomy_output.py" --raw b6_formats.tsv --seqs three.fa --out tax_fmt.tsv --method blast_lca 2>/dev/null
awk -F'\t' '$1=="asv_01" && $7=="Streptococcus"{a=1} $1=="asv_02" && $7=="Escherichia"{b=1} $1=="asv_03"{c=1} END{exit !(a&&b&&c)}' tax_fmt.tsv

echo ">> 7. build a taxonomy table for the mock ASVs"
$PY - "$DB" asv_seqs2.fasta asv_taxonomy.tsv <<'EOF'
import gzip, sys
def read_fa(p):
    op = gzip.open if p.endswith('.gz') else open
    d={}; n=None
    with op(p,'rt') as fh:
        for line in fh:
            line=line.rstrip('\n')
            if line.startswith('>'):
                parts=line[1:].split(None,1); n=parts[0]; d[n]=[parts[1] if len(parts)>1 else '','']
            elif n: d[n][1]+=line.strip()
    return d
db=read_fa(sys.argv[1]); wins={n:s[1][500:660] for n,s in db.items()}
asvs=read_fa(sys.argv[2])
R=["kingdom","phylum","class","order","family","genus","species"]
with open(sys.argv[3],'w') as out:
    out.write("asv_id\t"+ "\t".join(R)+"\n")
    for aid in asvs:
        seq=asvs[aid][1]; best=None; bd=99
        for name,w in wins.items():
            d=sum(1 for a,b in zip(seq,w) if a!=b)
            if d<bd: bd=d; best=name
        t=[x.strip() for x in db[best][0].split(';')]; t=(t+['']*7)[:7] if bd<=6 else ['Bacteria','','','','','','']
        out.write(aid+"\t"+"\t".join(t)+"\n")
EOF

echo ">> 8. finalize_table.py"
$PY - <<'EOF'
rows=[l.rstrip('\n').split('\t') for l in open('asv_counts2.tsv')][1:]
ids=[r[0] for r in rows]; tot={r[0]:sum(int(x) for x in r[1:]) for r in rows}
by_tot=sorted(ids,key=lambda i:tot[i]); flag=set(by_tot[:2])
R=["kingdom","phylum","class","order","family","genus","species"]
tax={l.split('\t')[0]:l.split('\t')[1:] for l in open('asv_taxonomy.tsv').read().splitlines()[1:]}
with open('contaminants.tsv','w') as fh:
    fh.write("asv_id\t"+"\t".join(R)+"\tfreq_p\tprev_p\tcontaminant\ttotal_counts\n")
    for i in ids:
        t=tax.get(i,['']*7)
        fh.write("\t".join([i]+t+["0.0001","0.02","yes" if i in flag else "no",str(tot[i])])+"\n")
EOF
$PY "$ROOT/bin/finalize_table.py" --seqs asv_seqs2.fasta --counts asv_counts2.tsv \
    --taxonomy asv_taxonomy.tsv --contaminants contaminants.tsv \
    --metadata "$ROOT/assets/test_data/metadata.tsv" \
    --remove-contaminants true --exclude-controls true
grep -q 'control samples : 3 detected' finalization_report.txt || { cat finalization_report.txt; exit 1; }
! head -1 asv_table_final.tsv | grep -q 'BLANK01'

test -s asv_table_final.tsv && test -s asv_table.biom && test -d taxon_tables
$PY -c "import json; d=json.load(open('asv_table.biom')); assert d['shape'][0]>0 and d['shape'][1]>0"

echo ">> 9. make_report.py"
printf 'contaminant ASVs: 2\n' > decontam_summary.txt
printf 'taxon\tkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies\tterm\tlog_fold_change\tse\tW\tp_value\tq_value\tsignificant\tpassed_sensitivity\nasv_x\tBacteria\tFirmicutes\t\t\t\t<script>alert(1)</script>\t\tconditiontreated\t1.23\t0.2\t6\t0.001\t0.02\tTRUE\tTRUE\n' > ancombc2_results.tsv
printf 'final ASVs : 10\n' > finalization_report.txt
$PY -c "import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(6,3)); ax.plot([1,2,3],[2,1,3]); fig.savefig('diversity_pcoa_bray.png',dpi=120)"
$PY "$ROOT/bin/make_report.py" --merged-counts asv_counts_wide.tsv \
    --final-counts asv_table_final.tsv --final-seqs asv_seqs_final.fasta \
    --taxonomy asv_taxonomy.tsv --decontam-stats decontam_summary.txt \
    --diversity-glob 'diversity_*.png' --ancombc2 ancombc2_results.tsv \
    --multiqc NO_FILE --metadata "$ROOT/assets/test_data/metadata.tsv" \
    --finalize-log finalization_report.txt \
    --params-b64 "$($PY -c 'import base64,json;print(base64.b64encode(json.dumps({"marker":"16S"}).encode()).decode())')" \
    --out-html ampliconflow_report.html --out-summary report_summary.tsv
grep -q 'Taxonomic composition' ampliconflow_report.html
grep -q 'data:image/png;base64' ampliconflow_report.html
grep -q '1 significant taxon-term pairs' ampliconflow_report.html
if grep -q '<script>alert' ampliconflow_report.html; then echo "report is not HTML-escaped"; exit 1; fi

echo ">> 10. collect_versions.py"
mkdir -p vtest/versions1 vtest/versions2 && cd vtest
printf 'FASTP_PE:\n  fastp: 0.24.0\n' > versions1/versions.yml
printf 'DADA2_ILLUMINA:\n  dada2: 1.34.0\n' > versions2/versions.yml
$PY "$ROOT/bin/collect_versions.py" --glob 'versions*/versions.yml' \
    --nextflow-version 25.04.6 --pipeline-version 0.1.1 --out pipeline_versions.yml
grep -q 'fastp:' pipeline_versions.yml
grep -q 'dada2:' pipeline_versions.yml && grep -q 'nextflow:' pipeline_versions.yml

echo
echo "ALL PYTHON-LAYER TESTS PASSED"