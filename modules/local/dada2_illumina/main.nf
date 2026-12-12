process DADA2_ILLUMINA {
    label 'R_AMPLICON'
    label 'process_high'

    input:
    path(fastqs, stageAs: 'input/*')
    path rscript
    val trunc_len_f
    val trunc_len_r
    val max_ee_f
    val max_ee_r
    val trunc_q
    val min_len
    val max_len
    val pooling
    val omega_a

    output:
    path 'illumina_asv_seqs.fasta'   , emit: seqfiles
    path 'illumina_asv_counts.tsv'   , emit: countfiles
    path 'illumina_read_tracking.tsv', emit: tracking
    path 'illumina_error_profile.png', emit: errplot
    path 'versions.yml'              , emit: versions

    script:
    """
    Rscript ${rscript} \\
        --input-dir input \\
        --prefix illumina \\
        --trunc-len-f ${trunc_len_f} \\
        --trunc-len-r ${trunc_len_r} \\
        --max-ee-f ${max_ee_f} \\
        --max-ee-r ${max_ee_r} \\
        --trunc-q ${trunc_q} \\
        --min-len ${min_len} \\
        --max-len ${max_len} \\
        --pooling ${pooling} \\
        --omega-a ${omega_a} \\
        --threads ${task.cpus}
    """

    stub:
    """
    printf '>illumina_asv_00001\\nACGT\\n' > illumina_asv_seqs.fasta
    printf 'asv_id\\tsample\\tcount\\nillumina_asv_00001\\tS1\\t10\\n' > illumina_asv_counts.tsv
    printf '\\tinput\\n' > illumina_read_tracking.tsv
    touch illumina_error_profile.png
    printf 'DADA2_ILLUMINA:\\n  dada2: stub\\n' > versions.yml
    """
}
