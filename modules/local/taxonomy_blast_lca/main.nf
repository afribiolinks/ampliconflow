process TAXONOMY_BLAST_LCA {
    label 'TOOLS'
    label 'process_medium'

    input:
    path(seqs, stageAs: 'input/*')
    path(ref, stageAs: 'ref/*')
    val perc_identity
    val top_hits
    val min_consensus
    path pyscript

    output:
    path 'asv_taxonomy.tsv', emit: taxonomy
    path 'blast6out.tsv'   , emit: hits
    path 'versions.yml'    , emit: versions

    script:
    """
    set -euo pipefail
    vsearch \\
        --usearch_global ${seqs} \\
        --db ${ref} \\
        --id ${perc_identity} \\
        --maxaccepts ${top_hits} \\
        --maxrejects 64 \\
        --query_cov 0.8 \\
        --strand both \\
        --notrunclabels \\
        --blast6out blast6out.tsv \\
        --threads ${task.cpus}

    python3 ${pyscript} \\
        --raw blast6out.tsv \\
        --ref ${ref} \\
        --seqs ${seqs} \\
        --min-consensus ${min_consensus} \\
        --out asv_taxonomy.tsv \\
        --method blast_lca

    {
        printf 'TAXONOMY_BLAST_LCA:\\n'
        printf '  vsearch: %s\\n' "\$(vsearch --version 2>&1 | head -n1 | sed 's/^vsearch v//; s/_.*//')"
        printf '  reference: %s\\n' "\$(basename ${ref})"
    } > versions.yml
    """

    stub:
    """
    printf 'asv_id\\tkingdom\\tphylum\\tclass\\torder\\tfamily\\tgenus\\tspecies\\n' > asv_taxonomy.tsv
    touch blast6out.tsv
    printf 'TAXONOMY_BLAST_LCA:\\n  vsearch: stub\\n' > versions.yml
    """
}
