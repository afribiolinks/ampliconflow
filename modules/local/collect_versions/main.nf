process COLLECT_VERSIONS {
    label 'AMPFLOW_PY'
    label 'process_low'

    input:
    path(version_files, stageAs: 'versions*/*')
    path pyscript
    val nextflow_version
    val pipeline_version

    output:
    path 'pipeline_versions.yml', emit: versions

    script:
    """
    python3 ${pyscript} \\
        --glob 'versions*/versions.yml' \\
        --nextflow-version '${nextflow_version}' \\
        --pipeline-version '${pipeline_version}' \\
        --out pipeline_versions.yml
    """

    stub:
    """
    touch pipeline_versions.yml
    """
}
