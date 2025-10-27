process BUILD_TREE {
    tag "phylogenetic_tree"
    label 'process_medium'
    publishDir "${params.outdir}/phylogeny", mode: 'copy'
    conda "${projectDir}/containers/environment.yml"

    input:
    path alignment

    output:
    path "collagen_tree.treefile", emit: tree
    path "collagen_tree.iqtree", emit: report
    path "collagen_tree.log", emit: log
    path "bootstrap_values.txt", emit: bootstrap
    path "versions.yml", emit: versions

    script:
    """
    iqtree2 -s ${alignment} \\
        -m MFP \\
        -bb ${params.bootstrap_replicates} \\
        -nt ${task.cpus} \\
        -pre collagen_tree \\
        -redo

    echo "=== Bootstrap Support Values ===" > bootstrap_values.txt
    cat collagen_tree.treefile >> bootstrap_values.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        iqtree: \$(iqtree2 --version 2>&1 | grep "IQ-TREE" | sed 's/IQ-TREE //g' | cut -d' ' -f2)
    END_VERSIONS
    """

    stub:
    """
    echo "(Human:0.05,Mouse:0.15);" > collagen_tree.treefile
    echo "IQ-TREE stub" > collagen_tree.iqtree
    echo "Log stub" > collagen_tree.log
    echo "Bootstrap stub" > bootstrap_values.txt
    echo '"${task.process}": {iqtree: "stub"}' > versions.yml
    """
}

process VISUALIZE_TREE {
    tag "tree_visualization"
    label 'process_low'
    publishDir "${params.outdir}/phylogeny", mode: 'copy'
    conda "${projectDir}/containers/environment.yml"

    input:
    path tree

    output:
    path "collagen_tree.png", emit: plot
    path "collagen_tree_circular.png", emit: circular_plot
    path "versions.yml", emit: versions

    script:
    """
    #!/usr/bin/env python3
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from Bio import Phylo

    tree = Phylo.read("${tree}", "newick")

    fig, ax = plt.subplots(figsize=(10, 6))
    Phylo.draw(tree, do_show=False, axes=ax)
    plt.title("COL1A1 Phylogenetic Tree", fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig("collagen_tree.png", dpi=300)
    plt.close()

    fig, ax = plt.subplots(figsize=(10, 10))
    Phylo.draw(tree, do_show=False, axes=ax)
    plt.title("COL1A1 Phylogenetic Tree (Circular)", fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig("collagen_tree_circular.png", dpi=300)

    import Bio
    with open("versions.yml", "w") as f:
        f.write('"${task.process}":\\n  biopython: "' + Bio.__version__ + '"\\n')
    """

    stub:
    """
    touch collagen_tree.png collagen_tree_circular.png
    echo '"${task.process}": {biopython: "stub"}' > versions.yml
    """
}
