process DECONTAM {
    label 'R_AMPLICON'
    label 'process_low'

    input:
    path(counts, stageAs: 'input/*')
    path(taxonomy, stageAs: 'input/*')
    path(metadata, stageAs: 'input/*')
    path rscript
    val run_flag
    val method
    val threshold
    val prev_thresh

    output:
    path 'contaminants.tsv'    , emit: contaminants
    path 'decontam_summary.txt', emit: stats
    path 'decontam_plots.png'  , emit: figures
    path 'versions.yml'        , emit: versions

    script:
    """
    Rscript ${rscript} \\
        --counts ${counts} \\
        --taxonomy ${taxonomy} \\
        --metadata ${metadata} \\
        --run ${run_flag} \\
        --method ${method} \\
        --threshold ${threshold} \\
        --prev-thresh ${prev_thresh}
    """

    stub:
    """
    printf 'asv_id\\tkingdom\\tphylum\\tclass\\torder\\tfamily\\tgenus\\tspecies\\tfreq_p\\tprev_p\\tcontaminant\\ttotal_counts\\n' > contaminants.tsv
    touch decontam_summary.txt decontam_plots.png
    printf 'DECONTAM:\\n  decontam: stub\\n' > versions.yml
    """
}
