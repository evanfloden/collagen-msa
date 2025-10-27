#!/usr/bin/env python3
"""
Generate comprehensive HTML report for COL1A1 analysis.
"""

import sys
import argparse
import base64
from pathlib import Path


def encode_image(image_path):
    """Encode image as base64 for embedding in HTML."""
    with open(image_path, 'rb') as f:
        return base64.b64encode(f.read()).decode()


def read_file(file_path):
    """Read text file content."""
    with open(file_path, 'r') as f:
        return f.read()


def generate_html_report(params):
    """Generate comprehensive HTML report."""

    html = f"""
<!DOCTYPE html>
<html>
<head>
    <meta charset="UTF-8">
    <title>COL1A1 Multiple Sequence Alignment Analysis Report</title>
    <style>
        body {{ font-family: Arial, sans-serif; margin: 40px; background-color: #f5f5f5; }}
        .container {{ max-width: 1200px; margin: 0 auto; background-color: white; padding: 40px; box-shadow: 0 0 10px rgba(0,0,0,0.1); }}
        h1 {{ color: #2c3e50; border-bottom: 3px solid #3498db; padding-bottom: 10px; }}
        h2 {{ color: #34495e; margin-top: 30px; border-bottom: 1px solid #bdc3c7; padding-bottom: 5px; }}
        .summary-box {{ background-color: #ecf0f1; padding: 20px; border-radius: 5px; margin: 20px 0; }}
        .figure {{ margin: 30px 0; text-align: center; }}
        .figure img {{ max-width: 100%; border: 1px solid #ddd; border-radius: 4px; padding: 5px; }}
        .figure-caption {{ font-style: italic; color: #7f8c8d; margin-top: 10px; }}
        table {{ border-collapse: collapse; width: 100%; margin: 20px 0; }}
        th, td {{ border: 1px solid #ddd; padding: 12px; text-align: left; }}
        th {{ background-color: #3498db; color: white; }}
        tr:nth-child(even) {{ background-color: #f2f2f2; }}
        .code-block {{ background-color: #f8f8f8; border-left: 4px solid #3498db; padding: 10px; margin: 10px 0; font-family: monospace; white-space: pre-wrap; }}
        .footer {{ margin-top: 40px; text-align: center; color: #7f8c8d; font-size: 0.9em; border-top: 1px solid #bdc3c7; padding-top: 20px; }}
    </style>
</head>
<body>
    <div class="container">
        <h1>🧬 COL1A1 Multiple Sequence Alignment Analysis</h1>
        <p><strong>Report generated:</strong> {params['date']}</p>

        <div class="summary-box">
            <h3>Analysis Summary</h3>
            <p><strong>Species analyzed:</strong> {params['n_species']}</p>
            <p><strong>Alignment length:</strong> {params['align_length']} amino acids</p>
            <p><strong>Purpose:</strong> Comparative analysis of collagen type I alpha 1 chain across ECM product source species</p>
        </div>

        <h2>1. Sequence Information</h2>
        <div class="code-block">{params['sequence_info']}</div>

        <h2>2. Pairwise Sequence Identity</h2>
        <p>The identity matrix shows pairwise sequence similarities between all species. Higher percentages indicate more similar sequences.</p>
        <div class="figure">
            <img src="data:image/png;base64,{encode_image(params['identity_plot'])}" alt="Identity Matrix">
            <div class="figure-caption">Figure 1: Pairwise sequence identity heatmap</div>
        </div>
        <p><strong>Key findings:</strong></p>
        <ul>
            <li>Most similar species pair indicates closest evolutionary relationship</li>
            <li>High identity (>90%) suggests potential biocompatibility between species for ECM applications</li>
            <li>Lower identity regions may indicate species-specific adaptations</li>
        </ul>

        <h2>3. Phylogenetic Relationships</h2>
        <p>Maximum likelihood phylogenetic tree showing evolutionary relationships based on COL1A1 sequences.</p>
        <div class="figure">
            <img src="data:image/png;base64,{encode_image(params['tree_plot'])}" alt="Phylogenetic Tree">
            <div class="figure-caption">Figure 2: COL1A1 phylogenetic tree</div>
        </div>
        <p><strong>Interpretation:</strong></p>
        <ul>
            <li>Branch lengths represent evolutionary distance</li>
            <li>Closely clustered species have more similar collagen sequences</li>
            <li>Tree topology reflects species relationships relevant to ECM product selection</li>
        </ul>

        <h2>4. Conservation Analysis</h2>
        <p>Conservation analysis identifies regions that are highly conserved (functionally important) versus variable regions.</p>
        <div class="figure">
            <img src="data:image/png;base64,{encode_image(params['conservation_plot'])}" alt="Conservation Plot">
            <div class="figure-caption">Figure 3: Sequence conservation across alignment</div>
        </div>
        <div class="code-block">{params['conservation_report']}</div>
        <p><strong>Biological significance:</strong></p>
        <ul>
            <li>Highly conserved regions (>90% identity) are likely critical for collagen structure/function</li>
            <li>Gly-X-Y repeats are characteristic of collagen triple helix domains</li>
            <li>Variable regions may affect immunogenicity in xenograft applications</li>
        </ul>

        <h2>5. Alignment Visualization</h2>
        <p>Visual representation of the multiple sequence alignment showing amino acid conservation patterns.</p>
        <div class="figure">
            <img src="data:image/png;base64,{encode_image(params['msa_segment'])}" alt="MSA Segment">
            <div class="figure-caption">Figure 4: Detailed alignment view (ClustalX coloring)</div>
        </div>
        <div class="figure">
            <img src="data:image/png;base64,{encode_image(params['msa_overview'])}" alt="MSA Overview">
            <div class="figure-caption">Figure 5: Full alignment overview</div>
        </div>

        <h2>6. Conclusions & Implications for ECM Products</h2>
        <div class="summary-box">
            <h3>Key Findings:</h3>
            <ul>
                <li><strong>Species relationships:</strong> The phylogenetic analysis reveals evolutionary distances between ECM source species</li>
                <li><strong>Conservation:</strong> High conservation in functional domains suggests preserved collagen function across species</li>
                <li><strong>Clinical relevance:</strong> Species with higher sequence identity to human may have better biocompatibility</li>
                <li><strong>Product selection:</strong> This analysis informs selection of optimal ECM product source species for specific applications</li>
            </ul>
        </div>

        <h2>7. Methods</h2>
        <p><strong>Sequence retrieval:</strong> COL1A1 protein sequences obtained from NCBI Protein database</p>
        <p><strong>Alignment:</strong> MUSCLE v5 multiple sequence alignment</p>
        <p><strong>Identity calculation:</strong> Pairwise sequence identity excluding gap positions</p>
        <p><strong>Phylogenetics:</strong> IQ-TREE maximum likelihood with automatic model selection, {params['bootstrap']} bootstrap replicates</p>
        <p><strong>Conservation:</strong> Per-position conservation scores, Gly-X-Y motif detection</p>

        <div class="footer">
            <p>Generated by Nextflow Collagen MSA Pipeline</p>
            <p>🤖 Analysis powered by BioPython, MUSCLE, IQ-TREE, and Python scientific stack</p>
        </div>
    </div>
</body>
</html>
"""
    return html


def main():
    parser = argparse.ArgumentParser(description="Generate HTML report for COL1A1 analysis")
    parser.add_argument("--sequence-info", required=True)
    parser.add_argument("--identity-plot", required=True)
    parser.add_argument("--tree-plot", required=True)
    parser.add_argument("--conservation-plot", required=True)
    parser.add_argument("--conservation-report", required=True)
    parser.add_argument("--msa-segment", required=True)
    parser.add_argument("--msa-overview", required=True)
    parser.add_argument("--output", default="collagen_analysis_report.html")
    parser.add_argument("--n-species", type=int, default=7)
    parser.add_argument("--align-length", type=int, default=1464)
    parser.add_argument("--bootstrap", type=int, default=1000)

    args = parser.parse_args()

    from datetime import datetime

    params = {
        'date': datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        'n_species': args.n_species,
        'align_length': args.align_length,
        'bootstrap': args.bootstrap,
        'sequence_info': read_file(args.sequence_info),
        'identity_plot': args.identity_plot,
        'tree_plot': args.tree_plot,
        'conservation_plot': args.conservation_plot,
        'conservation_report': read_file(args.conservation_report),
        'msa_segment': args.msa_segment,
        'msa_overview': args.msa_overview
    }

    print("Generating HTML report...", file=sys.stderr)
    html_content = generate_html_report(params)

    with open(args.output, 'w') as f:
        f.write(html_content)

    print(f"✓ Report saved to {args.output}", file=sys.stderr)
    print("\nSUCCESS: Report generation complete", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
