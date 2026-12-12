/*
 * Long-read denoising / clustering with vsearch.
 *   mode 'unoise' : derep → --cluster_unoise (UNOISE3) → --uchime3_denovo → map reads
 *                   For low-error reads (PacBio HiFi, ONT duplex / Q30+).
 *   mode 'cluster': derep → --cluster_size --consout (consensus OTUs at
 *                   --ont_cluster_id) → --uchime_denovo → map reads.
 *                   For simplex ONT, where almost every full-length read is
 *                   unique and abundance-based denoising finds nothing.
 * Output ids are branch-local; MERGE_ASV_TABLES re-addresses them by content.
 */
process VSEARCH_DENOISE {
    tag "${prefix}"
    label 'TOOLS'
    label 'process_medium'

    input:
    tuple val(prefix), val(mode), path(fastqs, stageAs: 'input/*')
    val minsize
    val unoise_alpha
    val cluster_id
    val map_id

    output:
    path "${prefix}_asv_seqs.fasta", emit: seqfiles
    path "${prefix}_asv_counts.tsv", emit: countfiles
    path "${prefix}_denoise.log"   , emit: log
    path 'versions.yml'            , emit: versions

    script:
    def mapId = (map_id as double) > 0 ? map_id : (mode == 'cluster' ? cluster_id : 0.97)
    """
    set -euo pipefail
    LOG=${prefix}_denoise.log
    : > \$LOG

    # ---------- 1. pool all reads; headers "<sample>:<n>" ----------
    : > all_reads.fa
    for fq in input/*.fastq.gz; do
        smp="\$(basename "\$fq" .filtered.fastq.gz)"
        gunzip -c "\$fq" | awk -v s="\$smp" 'NR%4==1 { n++; print ">" s ":" n } NR%4==2 { print }' >> all_reads.fa
    done
    printf 'mode: ${mode}\\nreads pooled: %s\\n' "\$(grep -c '^>' all_reads.fa || true)" >> \$LOG

    printf 'asv_id\\tsample\\tcount\\n' > ${prefix}_asv_counts.tsv
    : > ${prefix}_asv_seqs.fasta
    finish_empty() {
        printf '%s\\n' "\$1" >> \$LOG
        printf 'VSEARCH_DENOISE:\\n  vsearch: %s\\n' "\$(vsearch --version 2>&1 | head -n1 | sed 's/^vsearch v//; s/_.*//')" > versions.yml
        exit 0
    }
    [ -s all_reads.fa ] || finish_empty 'no input reads'

    # ---------- 2. dereplicate with abundance ----------
    vsearch --derep_fulllength all_reads.fa --sizeout --output uniques.fa \\
        --threads ${task.cpus} >> \$LOG 2>&1

    if [ "${mode}" = "unoise" ]; then
        # ---------- 3a. UNOISE3 denoising, then de novo chimeras ----------
        vsearch --cluster_unoise uniques.fa --minsize ${minsize} --unoise_alpha ${unoise_alpha} \\
            --sizein --sizeout --relabel zotu_ --centroids denoised.fa \\
            --threads ${task.cpus} >> \$LOG 2>&1
        [ -s denoised.fa ] || finish_empty 'no zOTUs after --cluster_unoise (lower --vsearch_minsize?)'
        vsearch --uchime3_denovo denoised.fa --nonchimeras nonchim.fa >> \$LOG 2>&1
    else
        # ---------- 3b. consensus OTUs, then de novo chimeras ----------
        vsearch --cluster_size uniques.fa --id ${cluster_id} --strand plus \\
            --sizein --sizeout --consout consensus.fa --fasta_width 0 \\
            --threads ${task.cpus} >> \$LOG 2>&1
        # consensus headers may carry several size= fields (centroid + cluster);
        # the last one is the cluster total. Keep clusters with size >= minsize.
        awk -v min=${minsize} '
            /^>/ {
                s = \$0; size = 0
                while (match(s, /size=[0-9]+/)) { size = substr(s, RSTART + 5, RLENGTH - 5) + 0; s = substr(s, RSTART + RLENGTH) }
                keep = (size >= min)
                if (keep) { n++; print ">otu_" n ";size=" size ";" }
                next
            }
            keep { print }' consensus.fa > consensus_kept.fa
        vsearch --sortbysize consensus_kept.fa --sizein --sizeout --fasta_width 0 \\
            --output denoised.fa >> \$LOG 2>&1
        [ -s denoised.fa ] || finish_empty 'no OTUs with size >= ${minsize} (lower --vsearch_minsize?)'
        vsearch --uchime_denovo denoised.fa --nonchimeras nonchim.fa >> \$LOG 2>&1
    fi
    [ -s nonchim.fa ] || finish_empty 'all candidate sequences were flagged as chimeric'

    vsearch --fastx_filter nonchim.fa --xsize --fastaout ${prefix}_asv_seqs.fasta >> \$LOG 2>&1

    # ---------- 4. map every read back onto the zOTUs/OTUs ----------
    vsearch --usearch_global all_reads.fa \\
        --db ${prefix}_asv_seqs.fasta \\
        --id ${mapId} \\
        --maxaccepts 1 --maxrejects 32 \\
        --strand plus \\
        --blast6out hits.tsv \\
        --threads ${task.cpus} >> \$LOG 2>&1

    # ---------- 5. long-format count table (sample = label before the last ':') ----------
    awk -F'\\t' 'BEGIN { OFS = "\\t" }
        {
            q = \$1; sub(/:[0-9]+\$/, "", q)
            cnt[\$2 SUBSEP q]++
        }
        END { for (k in cnt) { split(k, p, SUBSEP); print p[1], p[2], cnt[k] } }' hits.tsv \\
        | LC_ALL=C sort -t \$'\\t' -k1,1 -k2,2 >> ${prefix}_asv_counts.tsv
    printf 'sequences: %s\\nreads mapped: %s\\n' \\
        "\$(grep -c '^>' ${prefix}_asv_seqs.fasta)" "\$(wc -l < hits.tsv)" >> \$LOG

    {
        printf 'VSEARCH_DENOISE:\\n'
        printf '  vsearch: %s\\n' "\$(vsearch --version 2>&1 | head -n1 | sed 's/^vsearch v//; s/_.*//')"
    } > versions.yml
    """

    stub:
    """
    printf '>zotu_1\\nACGT\\n' > ${prefix}_asv_seqs.fasta
    printf 'asv_id\\tsample\\tcount\\nzotu_1\\tS1\\t10\\n' > ${prefix}_asv_counts.tsv
    touch ${prefix}_denoise.log
    printf 'VSEARCH_DENOISE:\\n  vsearch: stub\\n' > versions.yml
    """
}
