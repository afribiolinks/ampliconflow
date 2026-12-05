process AMPFLOW_REPORT {
    label 'AMPFLOW_PY'
    label 'process_low'

    input:
    path(merged_counts, stageAs: 'input/merged/*')
    path(final_counts, stageAs: 'input/*')
    path(final_seqs, stageAs: 'input/*')
    path(taxonomy, stageAs: 'input/*')
    path(decontam_stats, stageAs: 'input/*')
    path(diversity_figures, stageAs: 'diversity/*')
    path(ancombc2_results, stageAs: 'input/*')
    path(multiqc_report, stageAs: 'multiqc/*')
    path(metadata, stageAs: 'input/*')
    path(finalize_log, stageAs: 'input/*')
    path script
    val params_b64

    output:
    path 'ampliconflow_report.html', emit: report
    path 'report_summary.tsv'      , emit: summary
    path 'versions.yml'            , emit: versions

    script:
    """
    python3 ${script} \\
        --merged-counts ${merged_counts} \\
        --final-counts ${final_counts} \\
        --final-seqs ${final_seqs} \\
        --taxonomy ${taxonomy} \\
        --decontam-stats ${decontam_stats} \\
        --diversity-glob 'diversity/diversity_*.png' \\
        --ancombc2 ${ancombc2_results} \\
        --multiqc ${multiqc_report} \\
        --metadata ${metadata} \\
        --finalize-log ${finalize_log} \\
        --params-b64 '${params_b64}' \\
        --out-html ampliconflow_report.html \\
        --out-summary report_summary.tsv
    """

    stub:
    """
    touch ampliconflow_report.html report_summary.tsv
    printf 'AMPFLOW_REPORT:\\n  python: stub\\n' > versions.yml
    """
}
