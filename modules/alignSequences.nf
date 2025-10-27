process ALIGN_SEQUENCES {
    tag "MUSCLE_alignment"
    label 'process_medium'
    publishDir "${params.outdir}/alignment", mode: 'copy'
    conda "${projectDir}/containers/environment.yml"

    input:
    path sequences

    output:
    path "collagen_col1a1_aligned.fasta", emit: alignment
    path "alignment_stats.txt", emit: stats
    path "versions.yml", emit: versions

    script:
    """
    muscle -align ${sequences} \\
        -output collagen_col1a1_aligned.fasta \\
        -threads ${task.cpus}

    echo "=== COL1A1 Multiple Sequence Alignment Statistics ===" > alignment_stats.txt
    echo "Alignment tool: MUSCLE v5" >> alignment_stats.txt
    echo "Number of sequences: \$(grep -c '^>' ${sequences})" >> alignment_stats.txt
    echo "Date: \$(date)" >> alignment_stats.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        muscle: \$(muscle -version 2>&1 | head -1 | sed 's/muscle //g')
    END_VERSIONS
    """

    stub:
    """
    echo ">Human" > collagen_col1a1_aligned.fasta
    echo "MFSFVDLR" >> collagen_col1a1_aligned.fasta
    echo "Stub alignment" > alignment_stats.txt
    echo '"${task.process}": {muscle: "stub"}' > versions.yml
    """
}
