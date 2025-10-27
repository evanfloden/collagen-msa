process VISUALIZE_ALIGNMENT {
    tag "msa_visualization"
    label 'process_low'
    publishDir "${params.outdir}/visualization", mode: 'copy'
    conda "${projectDir}/containers/environment.yml"

    input:
    path alignment

    output:
    path "msa_segment.png", emit: segment
    path "msa_overview.png", emit: overview
    path "versions.yml", emit: versions

    script:
    """
    visualize_msa.py \\
        --alignment ${alignment} \\
        --output-segment msa_segment.png \\
        --output-overview msa_overview.png \\
        --segment-start ${params.viz_segment_start} \\
        --segment-length ${params.viz_segment_length}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    touch msa_segment.png msa_overview.png
    echo '"${task.process}": {python: "stub"}' > versions.yml
    """
}
