process VSEARCH_UCHIME_REF {
    label 'TOOLS'
    label 'process_medium'

    input:
    path(seqs, stageAs: 'input/*')
    path(ref, stageAs: 'ref/*')

    output:
    path 'nonchimeras.txt'  , emit: nonchimeras
    path 'chimeras.txt'     , emit: chimeras
    path 'uchime_report.txt', emit: report
    path 'versions.yml'     , emit: versions

    script:
    """
    set -euo pipefail
    if [ ! -s ${ref} ]; then
        # no reference supplied -> pass-through: every ASV is retained
        awk '/^>/{print substr(\$1,2)}' ${seqs} | LC_ALL=C sort > nonchimeras.txt
        : > chimeras.txt
        printf 'reference-based chimera check skipped (--uchime_ref not set)\\n' > uchime_report.txt
    else
        vsearch \\
            --uchime_ref ${seqs} \\
            --db ${ref} \\
            --nonchimeras nonchimeras.fa \\
            --chimeras chimeras.fa \\
            --threads ${task.cpus} > uchime_report.txt 2>&1
        awk '/^>/{print substr(\$1,2)}' nonchimeras.fa | LC_ALL=C sort > nonchimeras.txt
        awk '/^>/{print substr(\$1,2)}' chimeras.fa    | LC_ALL=C sort > chimeras.txt
    fi

    {
        printf 'VSEARCH_UCHIME_REF:\\n'
        printf '  vsearch: %s\\n' "\$(vsearch --version 2>&1 | head -n1 | sed 's/^vsearch v//; s/_.*//')"
    } > versions.yml
    """

    stub:
    """
    awk '/^>/{print substr(\$1,2)}' ${seqs} > nonchimeras.txt
    touch chimeras.txt uchime_report.txt
    printf 'VSEARCH_UCHIME_REF:\\n  vsearch: stub\\n' > versions.yml
    """
}
