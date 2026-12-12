process DADA2_PACBIO {
    label 'R_AMPLICON'
    label 'process_high'

    input:
    path(fastqs, stageAs: 'input/*')
    path rscript
    val min_len
    val max_len
    val omega_a

    output:
    path 'pacbio_asv_seqs.fasta'   , emit: seqfiles
    path 'pacbio_asv_counts.tsv'   , emit: countfiles
    path 'pacbio_read_tracking.tsv', emit: tracking
    path 'versions.yml'            , emit: versions

    script:
    """
    Rscript ${rscript} \\
        --input-dir input \\
        --prefix pacbio \\
        --min-len ${min_len} \\
        --max-len ${max_len} \\
        --omega-a ${omega_a} \\
        --threads ${task.cpus}
    """

    stub:
    """
    printf '>pacbio_asv_00001\\nACGT\\n' > pacbio_asv_seqs.fasta
    printf 'asv_id\\tsample\\tcount\\npacbio_asv_00001\\tS1\\t10\\n' > pacbio_asv_counts.tsv
    printf '\\tinput\\n' > pacbio_read_tracking.tsv
    printf 'DADA2_PACBIO:\\n  dada2: stub\\n' > versions.yml
    """
}
