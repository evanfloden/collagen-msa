process GENERATE_REPORT {
    tag "html_report"
    label 'process_low'
    publishDir "${params.outdir}/report", mode: 'copy'
    conda "${projectDir}/containers/environment.yml"

    input:
    path sequence_info
    path identity_plot
    path tree_plot
    path conservation_plot
    path conservation_report
    path msa_segment
    path msa_overview
    val n_species
    val align_length

    output:
    path "collagen_analysis_report.html", emit: report
    path "versions.yml", emit: versions

    script:
    """
    generate_html_report.py \\
        --sequence-info ${sequence_info} \\
        --identity-plot ${identity_plot} \\
        --tree-plot ${tree_plot} \\
        --conservation-plot ${conservation_plot} \\
        --conservation-report ${conservation_report} \\
        --msa-segment ${msa_segment} \\
        --msa-overview ${msa_overview} \\
        --output collagen_analysis_report.html \\
        --n-species ${n_species} \\
        --align-length ${align_length} \\
        --bootstrap ${params.bootstrap_replicates}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    echo "<html><body><h1>COL1A1 Analysis Report</h1></body></html>" > collagen_analysis_report.html
    echo '"${task.process}": {python: "stub"}' > versions.yml
    """
}
