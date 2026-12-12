process FASTTREE {
    label 'TOOLS'
    label 'process_medium'

    input:
    path(alignment, stageAs: 'input/*')

    output:
    path 'asv_tree.newick', emit: tree
    path 'versions.yml'   , emit: versions

    script:
    """
    set -euo pipefail
    TREEBIN="\$(command -v FastTreeMP || command -v FastTree || command -v fasttree)"
    if [ ! -s ${alignment} ]; then
        : > asv_tree.newick
    else
        OMP_NUM_THREADS=${task.cpus} \$TREEBIN -nt -gtr -quiet ${alignment} > asv_tree.newick 2> fasttree.log
    fi

    {
        printf 'FASTTREE:\\n'
        printf '  fasttree: %s\\n' "\$(\$TREEBIN -expert 2>&1 | head -n1 | grep -oE '[0-9]+\\.[0-9.]+' | head -n1)"
    } > versions.yml
    """

    stub:
    """
    touch asv_tree.newick
    printf 'FASTTREE:\\n  fasttree: stub\\n' > versions.yml
    """
}
