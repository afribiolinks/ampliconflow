process FILTER_CHIMERA_REF {
    label 'AMPFLOW_PY'
    label 'process_low'

    input:
    path(seqs, stageAs: 'input/*')
    path(counts, stageAs: 'input/*')
    path(nonchimeras, stageAs: 'input/*')
    path script
    val remove_flag

    output:
    path 'asv_seqs.nochim.fasta'       , emit: seqs
    path 'asv_counts_wide.nochim.tsv'  , emit: counts
    path 'chimera_flagged.tsv'         , emit: flagged
    path 'versions.yml'                , emit: versions

    script:
    """
    python3 ${script} \\
        --seqs ${seqs} \\
        --counts ${counts} \\
        --keep ${nonchimeras} \\
        --remove ${remove_flag} \\
        --out-seqs asv_seqs.nochim.fasta \\
        --out-counts asv_counts_wide.nochim.tsv \\
        --out-flagged chimera_flagged.tsv
    """

    stub:
    """
    cp ${seqs} asv_seqs.nochim.fasta
    cp ${counts} asv_counts_wide.nochim.tsv
    touch chimera_flagged.tsv
    printf 'FILTER_CHIMERA_REF:\\n  python: stub\\n' > versions.yml
    """
}
