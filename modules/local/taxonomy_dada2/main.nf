process TAXONOMY_DADA2 {
    label 'R_AMPLICON'
    label 'process_medium'

    input:
    path(seqs, stageAs: 'input/*')
    path(ref, stageAs: 'ref/*')
    path(species_ref, stageAs: 'species/*')
    path rscript
    val try_rc

    output:
    path 'asv_taxonomy.tsv', emit: taxonomy
    path 'taxonomy_log.txt', emit: log
    path 'versions.yml'    , emit: versions

    script:
    """
    Rscript ${rscript} \\
        --seqs ${seqs} \\
        --ref ${ref} \\
        --species ${species_ref} \\
        --threads ${task.cpus} \\
        --try-rc ${try_rc} \\
        2>&1 | tee taxonomy_log.txt
    test \${PIPESTATUS[0]} -eq 0
    """

    stub:
    """
    printf 'asv_id\\tkingdom\\tphylum\\tclass\\torder\\tfamily\\tgenus\\tspecies\\n' > asv_taxonomy.tsv
    touch taxonomy_log.txt
    printf 'TAXONOMY_DADA2:\\n  dada2: stub\\n' > versions.yml
    """
}
