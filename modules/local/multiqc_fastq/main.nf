process MULTIQC_FASTQ {
    label 'TOOLS'
    label 'process_low'

    input:
    path(fastqc_zips, stageAs: 'fastqc/*')
    path(fastp_jsons, stageAs: 'fastp/*')
    path(cutadapt_logs, stageAs: 'cutadapt/*')
    path(tracking, stageAs: 'tracking/*')
    path mqconfig

    output:
    path 'multiqc_report.html', emit: report
    path 'multiqc_data'       , emit: data, optional: true
    path 'versions.yml'       , emit: versions

    script:
    """
    mkdir -p fastqc fastp cutadapt tracking     # a platform may contribute no files
    multiqc fastqc fastp cutadapt tracking \\
        -o . \\
        --filename multiqc_report.html \\
        --force \\
        --title "ampliconflow QC" \\
        --config ${mqconfig} > multiqc_stdout.log 2>&1 || true

    if [ ! -f multiqc_report.html ]; then
        printf '<html><body><h3>MultiQC produced no output</h3></body></html>' > multiqc_report.html
    fi

    {
        printf 'MULTIQC_FASTQ:\\n'
        printf '  multiqc: %s\\n' "\$(multiqc --version 2>&1 | grep -oE '[0-9]+\\.[0-9.]+' | head -n1)"
    } > versions.yml
    """

    stub:
    """
    touch multiqc_report.html
    printf 'MULTIQC_FASTQ:\\n  multiqc: stub\\n' > versions.yml
    """
}
