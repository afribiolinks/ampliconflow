process MAFFT {
    label 'TOOLS'
    label 'process_medium'

    input:
    path(seqs, stageAs: 'input/*')

    output:
    path 'asv_alignment.fasta', emit: alignment
    path 'versions.yml'       , emit: versions

    script:
    """
    set -euo pipefail
    n=\$(grep -c '^>' ${seqs} || true)
    if [ "\$n" -lt 3 ]; then
        # fewer than 3 sequences: no meaningful tree; downstream skips phylogenetic metrics
        : > asv_alignment.fasta
    else
        # --adjustdirection prefixes reversed sequences with "_R_"; strip it so
        # tree tip labels keep matching the ASV ids
        mafft --auto --adjustdirection --thread ${task.cpus} ${seqs} 2> mafft.log \\
            | sed 's/^>_R_/>/' > asv_alignment.fasta
    fi

    {
        printf 'MAFFT:\\n'
        printf '  mafft: %s\\n' "\$(mafft --version 2>&1 | head -n1 | sed 's/^v//; s/ .*//')"
    } > versions.yml
    """

    stub:
    """
    touch asv_alignment.fasta
    printf 'MAFFT:\\n  mafft: stub\\n' > versions.yml
    """
}
