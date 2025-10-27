# COL1A1 Collagen MSA Pipeline - Deployment Guide

## Pipeline Overview

This Nextflow DSL2 pipeline performs comprehensive comparative analysis of COL1A1 (collagen type I alpha 1 chain) across 7 species from ECM product sources:
- Human, Mouse, Rat (lab models)
- Pig, Cow, Horse, Sheep (ECM product sources)

## Pipeline Architecture

### Modules Created (all DSL2 compliant)
1. **FETCH_SEQUENCES** - Retrieves COL1A1 sequences from NCBI Protein database
2. **ALIGN_SEQUENCES** - Multiple sequence alignment with MUSCLE v5
3. **CALCULATE_IDENTITY** - Pairwise identity matrix and heatmap
4. **BUILD_TREE** - Phylogenetic tree with IQ-TREE + bootstrap
5. **VISUALIZE_TREE** - Tree visualizations (rectangular + circular)
6. **ANALYZE_CONSERVATION** - Conservation analysis + Gly-X-Y motif detection
7. **VISUALIZE_ALIGNMENT** - MSA visualization with ClustalX coloring
8. **GENERATE_REPORT** - Comprehensive HTML report with all results

### Configuration
- **Wave** enabled for on-the-fly container building from conda environment
- **Profiles**: standard, docker, singularity, conda, seqera, test, debug
- **Resource management**: Dynamic allocation with retry strategy
- **Error handling**: Automatic retries with scaled resources

## Current Status

### ✅ Completed
- [x] Full DSL2 pipeline structure
- [x] All 8 process modules with script/stub blocks
- [x] Main workflow orchestration
- [x] Nextflow config with multiple profiles
- [x] Conda environment specification for Wave
- [x] Python analysis scripts (7 custom tools)
- [x] README and documentation
- [x] Stub mode validated (1.3s execution)

### 🔧 Needs Completion
- [ ] Wave container build troubleshooting (currently failing)
- [ ] Test with real data (2-3 species)
- [ ] Full 7-species validation run
- [ ] Deploy to Seqera Platform showcase workspace

## Deployment to Seqera Platform

### Prerequisites
1. Seqera Platform account with workspace access
2. Compute environment configured (AWS Batch recommended)
3. S3 bucket for work directory
4. Wave access enabled

### Step 1: Repository Setup
```bash
# Push code to GitHub
git init
git add .
git commit -m "Initial COL1A1 MSA pipeline"
git remote add origin <your-repo-url>
git push -u origin main
```

### Step 2: Seqera Platform Configuration

1. **Create New Pipeline**
   - Go to Seqera Platform → Launchpad
   - Click "Add Pipeline"
   - Repository: `<your-github-repo>`
   - Revision: `main`

2. **Configure Compute Environment**
   - Name: `collagen-msa-compute`
   - Platform: AWS Batch
   - Work directory: `s3://your-bucket/work`
   - Region: `us-east-1` (or your preferred region)

3. **Pipeline Parameters**
   ```groovy
   params {
       species = ['human', 'mouse', 'rat', 'pig', 'cow', 'horse', 'sheep']
       email = 'your.email@example.com'
       outdir = 's3://your-bucket/results/collagen-msa'
       bootstrap_replicates = 1000
   }
   ```

4. **Launch Configuration**
   - Profile: `seqera`
   - Container strategy: Wave (automatic)
   - Fusion: Enabled for S3 access

### Step 3: Test Run
```bash
# Small test with 2 species
nextflow run <your-repo> -profile seqera \
    --species human mouse \
    --email your@email.com \
    --outdir s3://your-bucket/results/test
```

### Step 4: Production Run
```bash
# Full analysis with all 7 species
nextflow run <your-repo> -profile seqera \
    --email your@email.com \
    --outdir s3://your-bucket/results/collagen-analysis
```

## Troubleshooting

### Issue: Wave Container Build Failing

**Current Problem**: Wave container build fails with conda environment

**Solutions**:

#### Option A: Use Pre-built Containers
Replace conda directive in modules with:
```groovy
container 'quay.io/biocontainers/mulled-v2-<hash>'
```

Find containers at: https://biocontainers.pro

#### Option B: Fix Conda Environment
The `containers/environment.yml` may need channel priorities:
```yaml
name: collagen-msa
channels:
  - conda-forge
  - bioconda
  - defaults
channel_priority: flexible
dependencies:
  - python=3.10
  - biopython=1.81
  - muscle=5.1
  - iqtree=2.2.2.6
  - numpy=1.24.3
  - pandas=1.5.3
  - matplotlib=3.7.1
  - seaborn=0.12.2
  - ete3=3.1.2
```

#### Option C: Use Dockerfile Instead
Create `containers/Dockerfile`:
```dockerfile
FROM continuumio/miniconda3:latest
COPY environment.yml /tmp/
RUN conda env create -f /tmp/environment.yml && conda clean -a
ENV PATH="/opt/conda/envs/collagen-msa/bin:$PATH"
```

Then update config:
```groovy
wave {
    enabled = true
    strategy = 'dockerfile'
}
```

### Issue: Species Parameter Not Passed

**Symptom**: `--species` shows empty in logs

**Fix**: Check main.nf line where species are passed:
```groovy
FETCH_SEQUENCES(
    params.species,  // Should be a list
    params.email
)
```

Verify in nextflow.config:
```groovy
params.species = ['human', 'mouse', 'rat', 'pig', 'cow', 'horse', 'sheep']
```

## Alternative: Pre-download Sequences

If Wave issues persist, create a simpler approach:

1. **Pre-fetch sequences locally**:
```bash
python bin/fetch_collagen_sequences.py \
    --species human mouse rat pig cow horse sheep \
    --email your@email.com \
    --output data/collagen_sequences.fasta
```

2. **Modify pipeline** to skip FETCH_SEQUENCES:
```groovy
workflow {
    sequences = Channel.fromPath("${projectDir}/data/collagen_sequences.fasta")
    ALIGN_SEQUENCES(sequences)
    // ... rest of pipeline
}
```

## Expected Outputs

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
│   └── bootstrap_values.txt
├── conservation/
│   ├── conservation_scores.csv
│   ├── conservation_plot.png
│   └── conservation_report.txt
├── visualization/
│   ├── msa_segment.png
│   └── msa_overview.png
└── report/
    └── collagen_analysis_report.html  ← Main deliverable
```

## Performance Estimates

- **Stub run**: ~1-2 seconds
- **2 species**: ~5-10 minutes
- **7 species**: ~15-30 minutes (depending on bootstrap replicates)

## Next Steps

1. **Immediate**: Fix Wave container building OR use pre-built biocontainers
2. **Testing**: Run with 2-3 species to validate end-to-end
3. **Validation**: Review outputs for scientific accuracy
4. **Deployment**: Push to Seqera Platform showcase
5. **Documentation**: Add scientific interpretation guide

## Resources

- Wave builds: https://wave.seqera.io
- Biocontainers: https://biocontainers.pro
- Seqera Platform docs: https://docs.seqera.io
- Pipeline template: https://github.com/nf-core/tools

## Support

For issues:
1. Check `.nextflow.log` for detailed errors
2. Inspect `work/` directory for failed tasks
3. Use `nextflow log <run-name>` for execution details
4. Enable debug profile: `-profile debug`
