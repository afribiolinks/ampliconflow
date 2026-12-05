process CAT_FASTQ_PE {
    tag "${meta.id}"
    label 'TOOLS'
    label 'process_low'

    input:
    tuple val(meta), path(r1_list, stageAs: 'r1_*/*'), path(r2_list, stageAs: 'r2_*/*')

    output:
    tuple val(meta), path("${meta.id}.merged_R1.fastq.gz"), path("${meta.id}.merged_R2.fastq.gz"), emit: reads
    path 'versions.yml'                                                                            , emit: versions

    script:
    // inputs are staged into r1_N/ and r2_N/ so an output can never overwrite an input
    def r1s = (r1_list instanceof List ? r1_list : [r1_list]).collect { "'${it}'" }
    def r2s = (r2_list instanceof List ? r2_list : [r2_list]).collect { "'${it}'" }
    if (r1s.size() != r2s.size()) error("Sample ${meta.id}: ${r1s.size()} R1 files but ${r2s.size()} R2 files")
    """
    set -euo pipefail
    to_gz() { for f in "\$@"; do case "\$f" in *.gz) cat "\$f" ;; *) gzip -c "\$f" ;; esac; done; }
    to_gz ${r1s.join(' ')} > ${meta.id}.merged_R1.fastq.gz
    to_gz ${r2s.join(' ')} > ${meta.id}.merged_R2.fastq.gz

    {
        printf 'CAT_FASTQ_PE:\\n'
        printf '  coreutils: %s\\n' "\$(cat --version 2>/dev/null | head -n1 | awk '{print \$NF}')"
    } > versions.yml
    """

    stub:
    """
    echo '' | gzip > ${meta.id}.merged_R1.fastq.gz
    echo '' | gzip > ${meta.id}.merged_R2.fastq.gz
    printf 'CAT_FASTQ_PE:\\n  coreutils: stub\\n' > versions.yml
    """
}
