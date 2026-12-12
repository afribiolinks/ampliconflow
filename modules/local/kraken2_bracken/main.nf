// Read-level taxonomic profile with Kraken 2 (Wood et al. 2019) and abundance re-estimation with
// Bracken (Lu et al. 2017), for comparison with the ASV / naive Bayes results (--run_kraken2).
// The database directory must hold the Kraken 2 files (hash.k2d, opts.k2d, taxo.k2d) and the Bracken
// file for the chosen read length: database<read_length>mers.kmer_distrib (made with bracken-build).
process KRAKEN2_BRACKEN {
    tag "${meta.id}"
    label 'TOOLS'
    label 'process_medium'

    input:
    tuple val(meta), path(reads, stageAs: 'input/*')
    path db
    val read_length
    val level
    val confidence
    val threshold

    output:
    path "${meta.id}.kreport"         , emit: kreport
    path "${meta.id}.bracken"         , emit: bracken
    path "${meta.id}.bracken.kreport" , emit: bracken_kreport
    path 'versions.yml'               , emit: versions

    script:
    def files = reads instanceof List ? reads : [reads]
    def paired = files.size() == 2 ? '--paired' : ''
    """
    set -euo pipefail
    if [ ! -f "${db}/database${read_length}mers.kmer_distrib" ]; then
        echo "Bracken file ${db}/database${read_length}mers.kmer_distrib is missing: run bracken-build -d ${db} -l ${read_length}, or set --bracken_read_length to a length the database has." >&2
        exit 1
    fi
    kraken2 --db ${db} --threads ${task.cpus} --confidence ${confidence} ${paired} \\
        --report ${meta.id}.kreport --output /dev/null ${files.join(' ')}
    bracken -d ${db} -i ${meta.id}.kreport -o ${meta.id}.bracken -w ${meta.id}.bracken.kreport \\
        -r ${read_length} -l ${level} -t ${threshold}

    {
        printf 'KRAKEN2_BRACKEN:\\n'
        printf '  kraken2: %s\\n' "\$(kraken2 --version | head -n1 | awk '{print \$NF}')"
        printf '  bracken: %s\\n' "\$(bracken -v 2>&1 | grep -oE '[0-9]+\\.[0-9.]+' | head -n1)"
    } > versions.yml
    """

    stub:
    """
    touch ${meta.id}.kreport ${meta.id}.bracken ${meta.id}.bracken.kreport
    printf 'KRAKEN2_BRACKEN:\\n  kraken2: stub\\n  bracken: stub\\n' > versions.yml
    """
}
