process ANCOMBC2 {
    label 'R_AMPLICON'
    label 'process_medium'

    input:
    path(counts, stageAs: 'input/*')
    path(taxonomy, stageAs: 'input/*')
    path(metadata, stageAs: 'input/*')
    path rscript
    val run_flag
    val formula
    val prev_cut
    val lib_cut

    output:
    path 'ancombc2_results.tsv'       , emit: results
    path 'ancombc2_global_results.tsv', emit: global
    path 'ancombc2_volcano.png'       , emit: figures
    path 'ancombc2_log.txt'           , emit: log
    path 'versions.yml'               , emit: versions

    script:
    // da_formula is validated in main.nf (column names joined by + * :), so it is shell-safe
    """
    Rscript ${rscript} \\
        --counts ${counts} \\
        --taxonomy ${taxonomy} \\
        --metadata ${metadata} \\
        --run ${run_flag} \\
        --formula '${formula}' \\
        --prev-cut ${prev_cut} \\
        --lib-cut ${lib_cut} \\
        --threads ${task.cpus}
    """

    stub:
    """
    printf 'taxon\\tterm\\tlog_fold_change\\tse\\tp_value\\tq_value\\tsignificant\\n' > ancombc2_results.tsv
    touch ancombc2_global_results.tsv ancombc2_volcano.png ancombc2_log.txt
    printf 'ANCOMBC2:\\n  ANCOMBC: stub\\n' > versions.yml
    """
}
