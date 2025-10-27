process CALCULATE_IDENTITY {
    tag "identity_matrix"
    label 'process_low'
    publishDir "${params.outdir}/identity", mode: 'copy'
    conda "${projectDir}/containers/environment.yml"

    input:
    path alignment

    output:
    path "identity_matrix.csv", emit: matrix
    path "identity_heatmap.png", emit: plot
    path "versions.yml", emit: versions

    script:
    """
    calculate_identity_matrix.py \\
        --alignment ${alignment} \\
        --output-matrix identity_matrix.csv \\
        --output-plot identity_heatmap.png

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        biopython: \$(python -c "import Bio; print(Bio.__version__)")
    END_VERSIONS
    """

    stub:
    """
    echo "Species,Human,Mouse" > identity_matrix.csv
    echo "Human,100.0,85.2" >> identity_matrix.csv
    touch identity_heatmap.png
    echo '"${task.process}": {python: "stub"}' > versions.yml
    """
}
