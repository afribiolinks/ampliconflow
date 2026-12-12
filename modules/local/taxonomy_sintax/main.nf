process TAXONOMY_SINTAX {
    label 'TOOLS'
    label 'process_medium'

    input:
    path(seqs, stageAs: 'input/*')
    path(ref, stageAs: 'ref/*')
    val consensus
    path pyscript

    output:
    path 'asv_taxonomy.tsv', emit: taxonomy
    path 'sintax_raw.tsv'  , emit: raw
    path 'versions.yml'    , emit: versions

    script:
    """
    set -euo pipefail
    # SINTAX needs ';tax=d:...,p:...' annotations in the reference headers
    if ! { gzip -cdf ${ref} | grep -m1 '^>' | grep -q 'tax='; }; then
        echo "ERROR: --tax_method sintax needs a SINTAX-formatted reference (headers like '>ID;tax=d:Bacteria,p:...')." >&2
        echo "       The DADA2 training sets do not have this format; use --tax_method dada2 or blast_lca with them." >&2
        exit 1
    fi

    vsearch \\
        --sintax ${seqs} \\
        --db ${ref} \\
        --sintax_cutoff ${consensus} \\
        --tabbedout sintax_raw.tsv \\
        --strand both \\
        --threads ${task.cpus}

    python3 ${pyscript} \\
        --raw sintax_raw.tsv \\
        --seqs ${seqs} \\
        --out asv_taxonomy.tsv \\
        --method sintax

    {
        printf 'TAXONOMY_SINTAX:\\n'
        printf '  vsearch: %s\\n' "\$(vsearch --version 2>&1 | head -n1 | sed 's/^vsearch v//; s/_.*//')"
        printf '  reference: %s\\n' "\$(basename ${ref})"
    } > versions.yml
    """

    stub:
    """
    printf 'asv_id\\tkingdom\\tphylum\\tclass\\torder\\tfamily\\tgenus\\tspecies\\n' > asv_taxonomy.tsv
    touch sintax_raw.tsv
    printf 'TAXONOMY_SINTAX:\\n  vsearch: stub\\n' > versions.yml
    """
}
