process VSEARCH_FASTQ_FILTER {
    tag "${meta.id}"
    label 'TOOLS'
    label 'process_low'

    input:
    tuple val(meta), path(fq, stageAs: 'input/*')
    val maxee_abs
    val pacbio_maxee_rate
    val ont_maxee_rate
    val min_len
    val max_len

    output:
    tuple val(meta), path("${meta.id}.filtered.fastq.gz"), emit: reads
    path "${meta.id}.filter.log", emit: logs
    path 'versions.yml'         , emit: versions

    script:
    // An absolute EE cap (--lr_maxee) wins; otherwise a per-base rate scales
    // with read length, which is what full-length 16S (~1.5 kb) needs.
    def rate     = meta.platform == 'pacbio' ? pacbio_maxee_rate : ont_maxee_rate
    def maxeeOpt = (maxee_abs as double) > 0 ? "--fastq_maxee ${maxee_abs}" : "--fastq_maxee_rate ${rate}"
    def maxlenOpt = (max_len as int) > 0 ? "--fastq_maxlen ${max_len}" : ''
    """
    vsearch \\
        --fastq_filter ${fq} \\
        --fastqout ${meta.id}.filtered.fastq \\
        ${maxeeOpt} \\
        --fastq_minlen ${min_len} \\
        ${maxlenOpt} \\
        --fastq_qmax 93 \\
        --threads ${task.cpus} \\
        > ${meta.id}.filter.log 2>&1

    gzip -f ${meta.id}.filtered.fastq

    {
        printf 'VSEARCH_FASTQ_FILTER:\\n'
        printf '  vsearch: %s\\n' "\$(vsearch --version 2>&1 | head -n1 | sed 's/^vsearch v//; s/_.*//')"
    } > versions.yml
    """

    stub:
    """
    echo '' | gzip > ${meta.id}.filtered.fastq.gz
    touch ${meta.id}.filter.log
    printf 'VSEARCH_FASTQ_FILTER:\\n  vsearch: stub\\n' > versions.yml
    """
}
