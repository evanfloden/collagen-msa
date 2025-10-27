#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

/*
========================================================================================
    COL1A1 COLLAGEN MULTIPLE SEQUENCE ALIGNMENT PIPELINE
========================================================================================
    Github : https://github.com/your-repo/collagen-msa-pipeline

    Comparative analysis of COL1A1 collagen sequences across ECM product source species
----------------------------------------------------------------------------------------
*/

// Print pipeline header
def printHeader() {
    log.info """
    ╔═══════════════════════════════════════════════════════════════════════╗
    ║                                                                       ║
    ║      COL1A1 Multiple Sequence Alignment Analysis Pipeline            ║
    ║                                                                       ║
    ║      Comparative analysis of collagen type I across species          ║
    ║                                                                       ║
    ╚═══════════════════════════════════════════════════════════════════════╝

    Species: ${params.species.join(', ')}
    Output : ${params.outdir}
    """.stripIndent()
}

printHeader()

/*
========================================================================================
    IMPORT MODULES
========================================================================================
*/

include { FETCH_SEQUENCES }       from './modules/fetchSequences'
include { ALIGN_SEQUENCES }       from './modules/alignSequences'
include { CALCULATE_IDENTITY }    from './modules/calculateIdentity'
include { BUILD_TREE }            from './modules/buildTree'
include { VISUALIZE_TREE }        from './modules/buildTree'
include { ANALYZE_CONSERVATION }  from './modules/analyzeConservation'
include { VISUALIZE_ALIGNMENT }   from './modules/visualizeAlignment'
include { GENERATE_REPORT }       from './modules/generateReport'

/*
========================================================================================
    MAIN WORKFLOW
========================================================================================
*/

workflow {

    // Step 1: Fetch COL1A1 sequences from NCBI
    log.info "Step 1: Fetching COL1A1 sequences from NCBI..."
    FETCH_SEQUENCES(
        params.species,
        params.email
    )

    // Step 2: Perform multiple sequence alignment
    log.info "Step 2: Performing multiple sequence alignment with MUSCLE..."
    ALIGN_SEQUENCES(
        FETCH_SEQUENCES.out.sequences
    )

    // Step 3: Calculate pairwise identity matrix
    log.info "Step 3: Calculating pairwise sequence identity..."
    CALCULATE_IDENTITY(
        ALIGN_SEQUENCES.out.alignment
    )

    // Step 4: Build phylogenetic tree
    log.info "Step 4: Building phylogenetic tree with IQ-TREE..."
    BUILD_TREE(
        ALIGN_SEQUENCES.out.alignment
    )

    // Step 5: Visualize phylogenetic tree
    log.info "Step 5: Visualizing phylogenetic tree..."
    VISUALIZE_TREE(
        BUILD_TREE.out.tree
    )

    // Step 6: Analyze sequence conservation
    log.info "Step 6: Analyzing conservation patterns..."
    ANALYZE_CONSERVATION(
        ALIGN_SEQUENCES.out.alignment
    )

    // Step 7: Visualize alignment
    log.info "Step 7: Creating alignment visualizations..."
    VISUALIZE_ALIGNMENT(
        ALIGN_SEQUENCES.out.alignment
    )

    // Step 8: Generate comprehensive HTML report
    log.info "Step 8: Generating final HTML report..."
    GENERATE_REPORT(
        FETCH_SEQUENCES.out.info,
        CALCULATE_IDENTITY.out.plot,
        VISUALIZE_TREE.out.plot,
        ANALYZE_CONSERVATION.out.plot,
        ANALYZE_CONSERVATION.out.report,
        VISUALIZE_ALIGNMENT.out.segment,
        VISUALIZE_ALIGNMENT.out.overview,
        params.species.size(),
        1464  // Approximate COL1A1 length
    )
}

/*
========================================================================================
    COMPLETION HANDLER
========================================================================================
*/

workflow.onComplete {
    log.info """
    ═══════════════════════════════════════════════════════════════════════
    Pipeline completed!
    Status    : ${workflow.success ? 'SUCCESS' : 'FAILED'}
    Duration  : ${workflow.duration}
    Results   : ${params.outdir}
    Report    : ${params.outdir}/report/collagen_analysis_report.html
    ═══════════════════════════════════════════════════════════════════════
    """.stripIndent()
}

workflow.onError {
    log.error "Pipeline failed: ${workflow.errorMessage}"
}
