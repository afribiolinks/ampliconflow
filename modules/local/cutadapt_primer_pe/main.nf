// IUPAC-aware reverse complement
def revcomp(String s) {
    def compl = [A:'T', T:'A', U:'A', G:'C', C:'G', R:'Y', Y:'R', S:'S', W:'W',
                 K:'M', M:'K', B:'V', V:'B', D:'H', H:'D', N:'N']
    return s.toUpperCase().reverse().collect { c -> compl[c] ?: 'N' }.join('')
}

process CUTADAPT_PRIMER_PE {
    tag "${meta.id}"
    label 'TOOLS'
    label 'process_low'

    input:
    tuple val(meta), path(r1, stageAs: 'input/*'), path(r2, stageAs: 'input/*')
    val mismatch
    val discard_untrimmed

    output:
    tuple val(meta), path("${meta.id}.trimmed_R1.fastq.gz"), path("${meta.id}.trimmed_R2.fastq.gz"), emit: reads
    path "${meta.id}.cutadapt.log", emit: logs
    path 'versions.yml'           , emit: versions

    script:
    def hasPrimers = meta.primer_f && meta.primer_r
    // cutadapt's -e is an ERROR RATE; convert "max N mismatches" into a rate
    def minLen  = hasPrimers ? [meta.primer_f.size(), meta.primer_r.size()].min() : 10
    def errRate = String.format(Locale.ROOT, '%.4f', Math.min(0.5d, (mismatch as double) / minLen))
    // Linked adapters: the 5' primer is anchored and required, the reverse
    // complement of the opposite primer (read-through on short amplicons) is
    // optional. One linked adapter per read means both ends are trimmed in a
    // single pass (two separate -g/-a adapters would trim only one: -n 1).
    def primerOpts = hasPrimers
        ? "-a '^${meta.primer_f}...${revcomp(meta.primer_r)}' -A '^${meta.primer_r}...${revcomp(meta.primer_f)}'"
        : ''
    def discardOpt = (hasPrimers && discard_untrimmed) ? '--discard-untrimmed' : ''
    """
    cutadapt \\
        ${primerOpts} \\
        -e ${errRate} \\
        ${discardOpt} \\
        --pair-filter=any \\
        --minimum-length 1 \\
        -j ${task.cpus} \\
        -o ${meta.id}.trimmed_R1.fastq.gz \\
        -p ${meta.id}.trimmed_R2.fastq.gz \\
        ${r1} ${r2} \\
        > ${meta.id}.cutadapt.log

    {
        printf 'CUTADAPT_PRIMER_PE:\\n'
        printf '  cutadapt: %s\\n' "\$(cutadapt --version 2>&1 | head -n1)"
    } > versions.yml
    """

    stub:
    """
    echo '' | gzip > ${meta.id}.trimmed_R1.fastq.gz
    echo '' | gzip > ${meta.id}.trimmed_R2.fastq.gz
    touch ${meta.id}.cutadapt.log
    printf 'CUTADAPT_PRIMER_PE:\\n  cutadapt: stub\\n' > versions.yml
    """
}
