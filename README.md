# Collagen Type I Multiple Sequence Alignment Pipeline

A Nextflow DSL2 pipeline for analyzing collagen type I sequences from commercial extracellular matrix (ECM) products.

## Overview

This pipeline performs multiple sequence alignment and phylogenetic analysis of collagen type I alpha 1 chain sequences from different mammalian species used in the top 10 commercial ECM products:

1. **Matrigel** - Mouse (Engelbreth-Holm-Swarm tumor)
2. **CorMatrix/Surgisis** - Porcine (Small Intestinal Submucosa) 
3. **AROA ECM** - Ovine (Forestomach matrix)
4. **Bovine Dermal Matrix** - Bovine (Fetal/Neonatal dermis)
5. **Various SIS/UBM Products** - Porcine (Multiple tissues)

## Pipeline Features

- **Sequence Validation**: Validates input FASTA sequences and generates statistics
- **Multiple Sequence Alignment**: Uses Clustal Omega, MUSCLE, MAFFT, or Python implementation
- **Phylogenetic Analysis**: Constructs phylogenetic trees to show evolutionary relationships
- **Comprehensive Reporting**: Generates HTML reports with analysis results
- **Flexible Tool Support**: Automatically detects available alignment tools

## Requirements

### Minimum Requirements
- Nextflow ≥23.04.0
- Python 3.6+
- Standard Unix tools (wget, grep, etc.)

### Optional Tools (for better alignment quality)
- Clustal Omega
- MUSCLE
- MAFFT
- FastTree

## Quick Start

1. **Clone or download the pipeline**:
   ```bash
   # The pipeline is already set up in the current directory
   cd collagen_msa_project
   ```

2. **Run the pipeline**:
   ```bash
   nextflow run main.nf
   ```

3. **View results**:
   ```bash
   # Open the HTML report
   firefox results/report/collagen_msa_report.html
   
   # Check alignment files
   ls results/alignment/
   
   # View phylogenetic tree
   cat results/phylogeny/collagen_tree.newick
   ```

## Input Data

The pipeline uses collagen type I alpha 1 sequences from:

- **Human** (P02452) - Reference sequence
- **Mouse** (P11087) - Matrigel source
- **Porcine** (A0A5G2QQE9) - SIS/UBM products
- **Bovine** (P02453) - Dermal matrix products  
- **Ovine** (W5P481) - Forestomach matrix products

All sequences are automatically downloaded from UniProt.

## Output Structure

```
results/
├── validation/
│   └── sequence_stats.txt          # Sequence validation results
├── alignment/
│   ├── collagen_alignment.aln      # Clustal format alignment
│   ├── collagen_alignment.fasta    # FASTA format alignment
│   └── alignment_info.txt          # Alignment statistics
├── phylogeny/
│   ├── collagen_tree.newick        # Phylogenetic tree
│   └── phylogeny_info.txt          # Tree construction info
├── report/
│   ├── collagen_msa_report.html    # Main HTML report
│   └── final_summary.txt           # Analysis summary
└── pipeline_info/
    ├── timeline.html               # Pipeline execution timeline
    ├── report.html                 # Pipeline execution report
    ├── trace.txt                   # Process execution trace
    └── dag.svg                     # Pipeline DAG
```

## Configuration

### Basic Parameters

```bash
# Input sequences file
--input_sequences sequences/all_collagen_col1a1.fasta

# Output directory
--outdir results

# Number of threads for alignment
--clustal_threads 4

# Enable/disable phylogenetic analysis
--phylogeny true

# Publishing mode for results
--publish_mode copy
```

### Advanced Configuration

Create a custom configuration file:

```nextflow
// custom.config
params {
    outdir = '/path/to/custom/results'
    clustal_threads = 8
    phylogeny = true
}

process {
    withName: 'MULTIPLE_SEQUENCE_ALIGNMENT' {
        memory = '16.GB'
        cpus = 8
    }
}
```

Run with custom config:
```bash
nextflow run main.nf -c custom.config
```

## Execution Profiles

### Local Execution (default)
```bash
nextflow run main.nf
```

### Docker Execution
```bash
nextflow run main.nf -profile docker
```

### Conda Environment
```bash
nextflow run main.nf -profile conda
```

### Seqera Platform
```bash
nextflow run main.nf -profile seqera
```

### HPC Cluster (SLURM)
```bash
nextflow run main.nf -profile cluster
```

## Scientific Background

### Commercial ECM Products Analysis

This pipeline addresses the need to understand sequence conservation and variation in collagen type I across species used in commercial ECM products:

| Product Category | Species | Tissue Source | Collagen Composition |
|------------------|---------|---------------|---------------------|
| Matrigel | Mouse | EHS Tumor | Col IV (0.4%), Laminin-111 |
| SIS Products | Porcine | Small Intestine | Col I (major), III, IV, V, VI |
| Ovine ECM | Sheep | Forestomach | 24 collagen types |
| Dermal Matrices | Bovine | Fetal Dermis | Col I (80-90%), III, IV, V |
| UBM Products | Porcine | Urinary Bladder | Col I, III, IV, elastin |

### Research Applications

- **Biomaterial Selection**: Understanding sequence differences for optimal ECM product selection
- **Species Compatibility**: Assessing evolutionary relationships for clinical applications  
- **Quality Control**: Comparative analysis of commercial ECM products
- **Bioengineering**: Informed design of tissue engineering scaffolds

## Troubleshooting

### Common Issues

1. **No alignment tools found**:
   - Pipeline will use built-in Python implementation
   - For better results, install Clustal Omega, MUSCLE, or MAFFT

2. **Memory issues**:
   - Increase memory allocation in nextflow.config
   - Reduce number of threads if needed

3. **Permission errors**:
   - Ensure write permissions in output directory
   - Check Nextflow work directory permissions

### Tool Installation

#### Clustal Omega (Recommended)
```bash
# Ubuntu/Debian
sudo apt-get install clustalo

# macOS with Homebrew
brew install clustal-omega

# Conda
conda install -c bioconda clustalo
```

#### MUSCLE
```bash
# Ubuntu/Debian  
sudo apt-get install muscle

# Conda
conda install -c bioconda muscle
```

#### MAFFT
```bash
# Ubuntu/Debian
sudo apt-get install mafft

# Conda
conda install -c bioconda mafft
```

## Citation

If you use this pipeline in your research, please cite:

```
Collagen Type I Multiple Sequence Alignment Pipeline
Seqera AI Analysis Tool
https://github.com/your-repo/collagen-msa
```

## Contact

For questions or support, please open an issue on the GitHub repository or contact the development team.

## License

This pipeline is released under the MIT License. See LICENSE file for details.