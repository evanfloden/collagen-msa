# COL1A1 Collagen Multiple Sequence Alignment Pipeline

Comprehensive Nextflow pipeline for comparative analysis of COL1A1 (collagen type I alpha 1 chain) sequences across extracellular matrix (ECM) product source species.

## Overview

This pipeline performs:
1. **Sequence retrieval** from NCBI for 7 species (human, mouse, rat, pig, cow, horse, sheep)
2. **Multiple sequence alignment** using MUSCLE v5
3. **Pairwise identity analysis** with heatmap visualization
4. **Phylogenetic tree construction** using IQ-TREE with bootstrap support
5. **Conservation analysis** identifying conserved regions and Gly-X-Y collagen motifs
6. **Alignment visualization** with ClustalX coloring
7. **Comprehensive HTML report** generation

## Quick Start

### Prerequisites
- Nextflow ≥ 23.04.0
- Docker, Singularity, or Conda (choose one)
- Internet connection (for NCBI sequence retrieval)

### Installation

```bash
git clone https://github.com/your-repo/collagen-msa-pipeline.git
cd collagen-msa-pipeline
```

### Run the pipeline

```bash
# Basic run (local, all species)
nextflow run main.nf --email your.email@example.com

# With Docker
nextflow run main.nf --email your.email@example.com -profile docker

# With specific species
nextflow run main.nf --email your.email@example.com --species human mouse pig cow

# Resume a previous run
nextflow run main.nf --email your.email@example.com -resume
```

## Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--email` | *required* | Email for NCBI API (required by NCBI) |
| `--species` | all 7 | Species to analyze: human, mouse, rat, pig, cow, horse, sheep |
| `--outdir` | `./results` | Output directory |
| `--bootstrap_replicates` | 1000 | Bootstrap replicates for phylogenetic tree |

## Outputs

```
results/
├── sequences/
│   ├── collagen_col1a1_sequences.fasta
│   └── collagen_col1a1_sequences_info.csv
├── alignment/
│   ├── collagen_col1a1_aligned.fasta
│   └── alignment_stats.txt
├── identity/
│   ├── identity_matrix.csv
│   └── identity_heatmap.png
├── phylogeny/
│   ├── collagen_tree.treefile
│   ├── collagen_tree.png
│   └── collagen_tree_circular.png
├── conservation/
│   ├── conservation_scores.csv
│   ├── conservation_plot.png
│   └── conservation_report.txt
├── visualization/
│   ├── msa_segment.png
│   └── msa_overview.png
└── report/
    └── collagen_analysis_report.html  ← Main report
```

## Profiles

- `standard`: Local execution (default)
- `docker`: Use Docker containers
- `singularity`: Use Singularity containers
- `conda`: Use Conda environments
- `seqera`: Run on Seqera Platform
- `test`: Stub run for testing
- `debug`: Enable debugging

## Testing

```bash
# Quick test (stub mode)
nextflow run main.nf -profile test

# Test with resume
nextflow run main.nf --email test@example.com -profile test -resume
```

## Seqera Platform Deployment

```bash
nextflow run main.nf --email your@email.com -profile seqera
```

## Pipeline Development

The pipeline uses:
- **DSL2** modular workflow design
- **Wave** for on-the-fly container building
- **Stub runs** for rapid testing
- **Resume capability** for incremental development

## Citation

If you use this pipeline, please cite:
- MUSCLE: Edgar RC (2004) Nucleic Acids Res
- IQ-TREE: Nguyen et al. (2015) Mol Biol Evol
- BioPython: Cock et al. (2009) Bioinformatics

## License

MIT License

## Contact

For issues and questions: https://github.com/your-repo/collagen-msa-pipeline/issues
