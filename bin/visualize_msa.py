#!/usr/bin/env python3
"""
Visualize multiple sequence alignment with conservation coloring.
"""

import sys
import argparse
from Bio import AlignIO
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap
import numpy as np


# ClustalX color scheme for amino acids
CLUSTAL_COLORS = {
    'G': '#FF9900',  # Orange - Glycine
    'P': '#FFFF00',  # Yellow - Proline
    'S': '#33FF00',  # Green - Small, hydrophilic
    'T': '#33FF00',
    'C': '#33FF00',
    'H': '#19CCFF',  # Cyan - Histidine
    'R': '#FF0000',  # Red - Positive charge
    'K': '#FF0000',
    'D': '#CC00FF',  # Magenta - Negative charge
    'E': '#CC00FF',
    'N': '#00FF00',  # Green - Polar
    'Q': '#00FF00',
    'I': '#0000FF',  # Blue - Hydrophobic
    'L': '#0000FF',
    'V': '#0000FF',
    'A': '#0000FF',
    'M': '#0000FF',
    'F': '#0000FF',
    'Y': '#33CCCC',  # Turquoise - Aromatic
    'W': '#33CCCC',
    '-': '#FFFFFF',  # White - Gap
}


def visualize_alignment_segment(alignment, start=0, end=100, output_file="msa_viz.png"):
    """
    Visualize a segment of the MSA with color coding.

    Args:
        alignment: Bio.Align.MultipleSeqAlignment object
        start: Start position (0-indexed)
        end: End position
        output_file: Output filename
    """
    n_seqs = len(alignment)
    segment_length = end - start

    # Create figure
    fig, ax = plt.subplots(figsize=(max(20, segment_length * 0.2), n_seqs * 0.5))

    # Extract segment
    species_names = [rec.id for rec in alignment]
    sequences = [str(rec.seq[start:end]) for rec in alignment]

    # Plot each sequence
    for i, (name, seq) in enumerate(zip(species_names, sequences)):
        for j, aa in enumerate(seq):
            color = CLUSTAL_COLORS.get(aa, '#CCCCCC')
            rect = mpatches.Rectangle((j, n_seqs - i - 1), 1, 1,
                                     facecolor=color, edgecolor='lightgray', linewidth=0.5)
            ax.add_patch(rect)
            # Add amino acid letter
            ax.text(j + 0.5, n_seqs - i - 0.5, aa,
                   ha='center', va='center', fontsize=8, fontfamily='monospace')

    # Set limits and labels
    ax.set_xlim(0, segment_length)
    ax.set_ylim(0, n_seqs)
    ax.set_yticks([n_seqs - i - 0.5 for i in range(n_seqs)])
    ax.set_yticklabels(species_names)
    ax.set_xticks(range(0, segment_length, 10))
    ax.set_xticklabels([str(start + i) for i in range(0, segment_length, 10)])
    ax.set_xlabel(f"Alignment Position ({start+1}-{end})", fontsize=10)
    ax.set_title("COL1A1 Multiple Sequence Alignment (ClustalX coloring)", fontsize=12, fontweight='bold')

    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f"✓ Saved alignment visualization to {output_file}", file=sys.stderr)


def create_overview_plot(alignment, output_file="msa_overview.png"):
    """
    Create an overview heatmap of the entire alignment showing conservation.

    Args:
        alignment: Bio.Align.MultipleSeqAlignment object
        output_file: Output filename
    """
    n_seqs = len(alignment)
    align_length = alignment.get_alignment_length()
    species_names = [rec.id for rec in alignment]

    # Create binary matrix: 1 for amino acid, 0 for gap
    matrix = np.zeros((n_seqs, align_length))
    for i, record in enumerate(alignment):
        for j, aa in enumerate(str(record.seq)):
            matrix[i, j] = 0 if aa == '-' else 1

    # Plot
    fig, ax = plt.subplots(figsize=(15, n_seqs * 0.3))
    im = ax.imshow(matrix, aspect='auto', cmap='Blues', interpolation='nearest')

    ax.set_yticks(range(n_seqs))
    ax.set_yticklabels(species_names)
    ax.set_xlabel("Alignment Position", fontsize=10)
    ax.set_title("COL1A1 Alignment Overview (Blue=Amino Acid, White=Gap)", fontsize=12, fontweight='bold')

    plt.colorbar(im, ax=ax, label='Presence')
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f"✓ Saved alignment overview to {output_file}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description="Visualize COL1A1 multiple sequence alignment")
    parser.add_argument("--alignment", required=True, help="Input alignment file (FASTA)")
    parser.add_argument("--output-segment", default="msa_segment.png", help="Detailed segment visualization")
    parser.add_argument("--output-overview", default="msa_overview.png", help="Full alignment overview")
    parser.add_argument("--segment-start", type=int, default=0, help="Start position for detailed view")
    parser.add_argument("--segment-length", type=int, default=100, help="Length of segment to visualize")

    args = parser.parse_args()

    print(f"Reading alignment from {args.alignment}...", file=sys.stderr)
    alignment = AlignIO.read(args.alignment, "fasta")
    align_length = alignment.get_alignment_length()
    print(f"✓ Loaded alignment: {len(alignment)} sequences, {align_length} positions", file=sys.stderr)

    # Adjust segment if needed
    segment_end = min(args.segment_start + args.segment_length, align_length)

    print(f"Creating detailed visualization for positions {args.segment_start}-{segment_end}...", file=sys.stderr)
    visualize_alignment_segment(alignment, args.segment_start, segment_end, args.output_segment)

    print("Creating alignment overview...", file=sys.stderr)
    create_overview_plot(alignment, args.output_overview)

    print("\nSUCCESS: Alignment visualization complete", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
