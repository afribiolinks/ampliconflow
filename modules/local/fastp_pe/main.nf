process FASTP_PE {
    tag "${meta.id}"
    label 'TOOLS'
    label 'process_low'

    input:
    tuple val(meta), path(r1, stageAs: 'input/*'), path(r2, stageAs: 'input/*')
    val trim_adapters
    val polyg_trim

    output:
    tuple val(meta), path("${meta.id}.fastp_R1.fastq.gz"), path("${meta.id}.fastp_R2.fastq.gz"), emit: reads
    path "${meta.id}_fastp.json", emit: json
    path "${meta.id}_fastp.html", emit: html
    path "${meta.id}_fastp.log" , emit: log
    path 'versions.yml'         , emit: versions

    script:
    def adapter_opt = trim_adapters ? '--detect_adapter_for_pe' : '--disable_adapter_trimming'
    def polyg_opt   = polyg_trim   ? '--trim_poly_g'            : '--disable_trim_poly_g'
    """
    fastp \\
        --in1 ${r1} \\
        --in2 ${r2} \\
        --out1 ${meta.id}.fastp_R1.fastq.gz \\
        --out2 ${meta.id}.fastp_R2.fastq.gz \\
        ${adapter_opt} \\
        ${polyg_opt} \\
        --qualified_quality_phred 15 \\
        --unqualified_percent_limit 40 \\
        --n_base_limit 5 \\
        --thread ${task.cpus} \\
        --json ${meta.id}_fastp.json \\
        --html ${meta.id}_fastp.html \\
        2> ${meta.id}_fastp.log

    {
        printf 'FASTP_PE:\\n'
        printf '  fastp: %s\\n' "\$(fastp --version 2>&1 | head -n1 | sed 's/^fastp //')"
    } > versions.yml
    """

    stub:
    """
    echo '' | gzip > ${meta.id}.fastp_R1.fastq.gz
    echo '' | gzip > ${meta.id}.fastp_R2.fastq.gz
    echo '{}' > ${meta.id}_fastp.json
    touch ${meta.id}_fastp.html ${meta.id}_fastp.log
    printf 'FASTP_PE:\\n  fastp: stub\\n' > versions.yml
    """
}
