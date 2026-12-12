process PREPARE_METADATA {
    label 'AMPFLOW_PY'
    label 'process_low'

    input:
    path(user_metadata, stageAs: 'input/*')
    path script
    val sample_info_b64

    output:
    path 'metadata.tsv'       , emit: metadata
    path 'metadata_report.txt', emit: log
    path 'versions.yml'       , emit: versions

    script:
    """
    python3 ${script} \\
        --metadata ${user_metadata} \\
        --sample-info-b64 '${sample_info_b64}' \\
        --out metadata.tsv \\
        --report metadata_report.txt
    """

    stub:
    """
    printf 'sample\\tplatform\\tcontrol_type\\n' > metadata.tsv
    touch metadata_report.txt
    printf 'PREPARE_METADATA:\\n  python: stub\\n' > versions.yml
    """
}
