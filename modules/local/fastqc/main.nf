// FastQC on the raw (lane-merged) reads of every platform, before any trimming,
// so MultiQC shows per-base quality, GC content, length distribution, N content
// and duplication for Illumina, PacBio and Nanopore alike.
process FASTQC {
    tag "${meta.id}"
    label 'TOOLS'
    label 'process_low'

    input:
    tuple val(meta), path(reads, stageAs: 'input/*')

    output:
    path '*_fastqc.zip' , emit: zip
    path '*_fastqc.html', emit: html
    path 'versions.yml' , emit: versions

    script:
    // long reads: one bar per base is unreadable at 1.5 kb, FastQC's default grouping is kept
    """
    fastqc --threads ${task.cpus} --quiet --outdir . ${reads}

    {
        printf 'FASTQC:\\n'
        printf '  fastqc: %s\\n' "\$(fastqc --version 2>&1 | sed 's/^FastQC v//')"
    } > versions.yml
    """

    stub:
    """
    for f in ${reads}; do n=\$(basename "\$f"); n=\${n%.gz}; n=\${n%.fastq}; n=\${n%.fq}; touch "\${n}_fastqc.zip" "\${n}_fastqc.html"; done
    printf 'FASTQC:\\n  fastqc: stub\\n' > versions.yml
    """
}
