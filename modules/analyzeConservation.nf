process ANALYZE_CONSERVATION {
    tag "conservation_analysis"
    label 'process_low'
    publishDir "${params.outdir}/conservation", mode: 'copy'
    conda "${projectDir}/containers/environment.yml"

    input:
    path alignment

    output:
    path "conservation_scores.csv", emit: scores
    path "conservation_plot.png", emit: plot
    path "conservation_report.txt", emit: report
    path "versions.yml", emit: versions

    script:
    """
    analyze_conservation.py \\
        --alignment ${alignment} \\
        --output-csv conservation_scores.csv \\
        --output-plot conservation_plot.png \\
        --output-report conservation_report.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    echo "position,conservation_score" > conservation_scores.csv
    echo "1,0.95" >> conservation_scores.csv
    touch conservation_plot.png
    echo "Conservation report stub" > conservation_report.txt
    echo '"${task.process}": {python: "stub"}' > versions.yml
    """
}
