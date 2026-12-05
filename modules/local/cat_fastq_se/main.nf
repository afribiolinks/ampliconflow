process CAT_FASTQ_SE {
    tag "${meta.id}"
    label 'TOOLS'
    label 'process_low'

    input:
    tuple val(meta), path(r_list, stageAs: 'in_*/*')

    output:
    tuple val(meta), path("${meta.id}.merged.fastq.gz"), emit: reads
    path 'versions.yml'                                , emit: versions

    script:
    def rs = (r_list instanceof List ? r_list : [r_list]).collect { "'${it}'" }
    """
    set -euo pipefail
    to_gz() { for f in "\$@"; do case "\$f" in *.gz) cat "\$f" ;; *) gzip -c "\$f" ;; esac; done; }
    to_gz ${rs.join(' ')} > ${meta.id}.merged.fastq.gz

    {
        printf 'CAT_FASTQ_SE:\\n'
        printf '  coreutils: %s\\n' "\$(cat --version 2>/dev/null | head -n1 | awk '{print \$NF}')"
    } > versions.yml
    """

    stub:
    """
    echo '' | gzip > ${meta.id}.merged.fastq.gz
    printf 'CAT_FASTQ_SE:\\n  coreutils: stub\\n' > versions.yml
    """
}
