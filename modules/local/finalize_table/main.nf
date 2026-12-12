process FINALIZE_TABLE {
    label 'AMPFLOW_PY'
    label 'process_low'

    input:
    path(seqs, stageAs: 'input/*')
    path(counts, stageAs: 'input/*')
    path(taxonomy, stageAs: 'input/*')
    path(contaminants, stageAs: 'input/*')
    path(metadata, stageAs: 'input/*')
    path script
    val remove_contaminants
    val exclude_controls
    val remove_organelles

    output:
    path 'asv_seqs_final.fasta'   , emit: seqs
    path 'asv_table_final.tsv'    , emit: counts
    path 'asv_table_relative.tsv' , emit: relative
    path 'asv_table_full.tsv'     , emit: full
    path 'taxon_tables/*.tsv'     , emit: taxon_tables
    path 'sample_summary.tsv'     , emit: summary
    path 'asv_table.biom'         , emit: biom
    path 'organelle_asvs.tsv'     , emit: organelles
    path 'krona/*.krona.tsv'      , emit: krona, optional: true
    path 'finalization_report.txt', emit: log
    path 'versions.yml'           , emit: versions

    script:
    """
    python3 ${script} \\
        --seqs ${seqs} \\
        --counts ${counts} \\
        --taxonomy ${taxonomy} \\
        --contaminants ${contaminants} \\
        --metadata ${metadata} \\
        --remove-contaminants ${remove_contaminants} \\
        --exclude-controls ${exclude_controls} \\
        --remove-organelles ${remove_organelles}
    """

    stub:
    """
    mkdir -p taxon_tables krona
    touch organelle_asvs.tsv krona/stub.krona.tsv
    cp ${seqs} asv_seqs_final.fasta
    cp ${counts} asv_table_final.tsv
    touch asv_table_relative.tsv asv_table_full.tsv taxon_tables/genus_counts.tsv \\
          sample_summary.tsv asv_table.biom finalization_report.txt
    printf 'FINALIZE_TABLE:\\n  python: stub\\n' > versions.yml
    """
}
