process IQTREE {
    label 'TOOLS'
    label 'process_high'

    input:
    path(alignment, stageAs: 'input/*')

    output:
    path 'asv_tree.newick', emit: tree
    path 'asv_tree.log'   , emit: log, optional: true
    path 'versions.yml'   , emit: versions

    script:
    """
    set -euo pipefail
    IQBIN="\$(command -v iqtree2 || command -v iqtree)"
    n=\$(grep -c '^>' ${alignment} || true)
    if [ "\$n" -lt 4 ]; then
        # IQ-TREE needs at least 4 sequences
        : > asv_tree.newick
    else
        \$IQBIN -s ${alignment} \\
            -m GTR+F+G \\
            -T ${task.cpus} \\
            --seed 12345 \\
            --redo \\
            -pre asv_tree > iqtree_stdout.log 2>&1
        mv asv_tree.treefile asv_tree.newick
    fi

    {
        printf 'IQTREE:\\n'
        printf '  iqtree: %s\\n' "\$(\$IQBIN --version 2>&1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -n1)"
    } > versions.yml
    """

    stub:
    """
    touch asv_tree.newick
    printf 'IQTREE:\\n  iqtree: stub\\n' > versions.yml
    """
}
