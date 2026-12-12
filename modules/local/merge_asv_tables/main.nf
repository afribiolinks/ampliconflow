process MERGE_ASV_TABLES {
    label 'AMPFLOW_PY'
    label 'process_low'

    input:
    path(seq_files, stageAs: 'input/*')
    path(count_files, stageAs: 'input/*')
    path script

    output:
    path 'asv_seqs.fasta'        , emit: seqs
    path 'asv_counts_wide.tsv'   , emit: counts
    path 'asv_counts_long.tsv'   , emit: long
    path 'asv_table_summary.tsv' , emit: summary
    path 'merge_report.txt'      , emit: log
    path 'versions.yml'          , emit: versions

    script:
    """
    python3 ${script} \\
        --seq-glob 'input/*_asv_seqs.fasta' \\
        --count-glob 'input/*_asv_counts.tsv' \\
        --out-seqs asv_seqs.fasta \\
        --out-wide asv_counts_wide.tsv \\
        --out-long asv_counts_long.tsv \\
        --out-summary asv_table_summary.tsv \\
        --out-report merge_report.txt
    """

    stub:
    """
    printf '>asv_000000000000\\nACGT\\n' > asv_seqs.fasta
    printf 'asv_id\\tS1\\nasv_000000000000\\t10\\n' > asv_counts_wide.tsv
    printf 'asv_id\\tsample\\tcount\\n' > asv_counts_long.tsv
    touch asv_table_summary.tsv merge_report.txt
    printf 'MERGE_ASV_TABLES:\\n  python: stub\\n' > versions.yml
    """
}
