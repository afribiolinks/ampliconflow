// Interactive Krona chart (one ring chart per sample) from the per-sample
// lineage tables written by FINALIZE_TABLE (ktImportText: count<TAB>rank1<TAB>rank2...).
process KRONA {
    label 'TOOLS'
    label 'process_low'

    input:
    path(tables, stageAs: 'input/*')

    output:
    path 'krona.html'  , emit: html
    path 'versions.yml', emit: versions

    script:
    """
    set -euo pipefail
    args=()
    for f in input/*.krona.tsv; do
        name=\$(basename "\$f" .krona.tsv)
        args+=("\$f,\$name")
    done
    ktImportText -o krona.html "\${args[@]}"

    {
        printf 'KRONA:\\n'
        printf '  krona: %s\\n' "\$(ktImportText 2>&1 | grep -oE 'KronaTools [0-9.]+' | head -n1 | awk '{print \$2}')"
    } > versions.yml
    """

    stub:
    """
    touch krona.html
    printf 'KRONA:\\n  krona: stub\\n' > versions.yml
    """
}
