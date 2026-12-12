// IUPAC-aware reverse complement
def revcomp(String s) {
    def compl = [A:'T', T:'A', U:'A', G:'C', C:'G', R:'Y', Y:'R', S:'S', W:'W',
                 K:'M', M:'K', B:'V', V:'B', D:'H', H:'D', N:'N']
    return s.toUpperCase().reverse().collect { c -> compl[c] ?: 'N' }.join('')
}

process CUTADAPT_PRIMER_SE {
    tag "${meta.id}"
    label 'TOOLS'
    label 'process_low'

    input:
    tuple val(meta), path(fq, stageAs: 'input/*')
    val mismatch
    val discard_untrimmed

    output:
    tuple val(meta), path("${meta.id}.trimmed.fastq.gz"), emit: reads
    path "${meta.id}.cutadapt.log", emit: logs
    path 'versions.yml'           , emit: versions

    script:
    def hasPrimers = meta.primer_f && meta.primer_r
    def minLen  = hasPrimers ? [meta.primer_f.size(), meta.primer_r.size()].min() : 10
    def errRate = String.format(Locale.ROOT, '%.4f', Math.min(0.5d, (mismatch as double) / minLen))
    // Full-length amplicons: both primers are required (-g linked adapter).
    // PacBio HiFi: primers sit at the read ends → anchor with ^...$
    // ONT: leading/trailing adapter or barcode remnants are common → unanchored
    def anchored = (meta.platform == 'pacbio') ? '^' : ''
    def tail     = (meta.platform == 'pacbio') ? '$' : ''
    def primerOpts = hasPrimers ? "-g '${anchored}${meta.primer_f}...${revcomp(meta.primer_r)}${tail}' --revcomp" : ''
    def discardOpt = (hasPrimers && discard_untrimmed) ? '--discard-untrimmed' : ''
    """
    cutadapt \\
        ${primerOpts} \\
        -e ${errRate} \\
        ${discardOpt} \\
        --minimum-length 1 \\
        -j ${task.cpus} \\
        -o ${meta.id}.trimmed.fastq.gz \\
        ${fq} \\
        > ${meta.id}.cutadapt.log

    {
        printf 'CUTADAPT_PRIMER_SE:\\n'
        printf '  cutadapt: %s\\n' "\$(cutadapt --version 2>&1 | head -n1)"
    } > versions.yml
    """

    stub:
    """
    echo '' | gzip > ${meta.id}.trimmed.fastq.gz
    touch ${meta.id}.cutadapt.log
    printf 'CUTADAPT_PRIMER_SE:\\n  cutadapt: stub\\n' > versions.yml
    """
}
