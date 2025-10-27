process FETCH_SEQUENCES {
    tag "COL1A1_sequences"
    label 'process_low'
    publishDir "${params.outdir}/sequences", mode: 'copy'
    conda "${projectDir}/containers/environment.yml"

    input:
    val species_list
    val email

    output:
    path "collagen_col1a1_sequences.fasta", emit: sequences
    path "collagen_col1a1_sequences_info.csv", emit: info
    path "versions.yml", emit: versions

    script:
    // Handle both list and comma-separated string
    def species_arg = species_list instanceof List ? species_list.join(' ') : species_list.toString().replaceAll(',', ' ')
    """
    fetch_collagen_sequences.py \\
        --species ${species_arg} \\
        --output collagen_col1a1_sequences.fasta \\
        --email ${email}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        biopython: \$(python -c "import Bio; print(Bio.__version__)")
    END_VERSIONS
    """

    stub:
    """
    echo ">Human_COL1A1" > collagen_col1a1_sequences.fasta
    echo "MFSFVDLRLLLLLAATALLTHGQEDGVVGPQGPPGPQGPPGPPGPVGPVGARGPPGPQG" >> collagen_col1a1_sequences.fasta
    echo "species,scientific_name,accession,length_aa,status" > collagen_col1a1_sequences_info.csv
    echo "Human,Homo sapiens,NP_000079.2,1464,success" >> collagen_col1a1_sequences_info.csv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        biopython: stub
    END_VERSIONS
    """
}
