process DIVERSITY {
    label 'R_AMPLICON'
    label 'process_medium'

    input:
    path(counts, stageAs: 'input/*')
    path(tree, stageAs: 'tree/*')
    path(metadata, stageAs: 'input/*')
    path rscript
    val run_flag
    val depth
    val seed
    val alpha_metrics
    val beta_metrics
    val unifrac_variants

    output:
    path 'alpha_diversity.tsv'  , emit: alpha
    path 'beta_*_distmat.tsv'   , emit: distmats, optional: true
    path 'beta_*_pcoa.tsv'      , emit: pcoa    , optional: true
    path 'diversity_*.png'      , emit: figures
    path 'phyloseq_object.Rds'  , emit: phyloseq
    path 'diversity_log.txt'    , emit: log
    path 'versions.yml'         , emit: versions

    script:
    """
    Rscript ${rscript} \\
        --counts ${counts} \\
        --tree ${tree} \\
        --metadata ${metadata} \\
        --run ${run_flag} \\
        --depth ${depth} \\
        --seed ${seed} \\
        --alpha '${alpha_metrics}' \\
        --beta '${beta_metrics}' \\
        --unifrac '${unifrac_variants}'
    """

    stub:
    """
    touch alpha_diversity.tsv diversity_rarefaction.png phyloseq_object.Rds diversity_log.txt
    printf 'DIVERSITY:\\n  phyloseq: stub\\n' > versions.yml
    """
}
