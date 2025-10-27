#!/usr/bin/env python3
"""
Calculate pairwise sequence identity matrix from aligned sequences and visualize as heatmap.
"""

import sys
import argparse
import pandas as pd
import numpy as np
from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment
import matplotlib.pyplot as plt
import seaborn as sns


def calculate_pairwise_identity(seq1, seq2):
    """
    Calculate percentage identity between two aligned sequences.

    Args:
        seq1, seq2: Aligned sequence strings

    Returns:
        Percentage identity (0-100)
    """
    if len(seq1) != len(seq2):
        raise ValueError("Sequences must be aligned and of equal length")

    matches = 0
    total = 0

    for a, b in zip(seq1, seq2):
        # Skip positions where either sequence has a gap
        if a != '-' and b != '-':
            total += 1
            if a == b:
                matches += 1

    if total == 0:
        return 0.0

    return (matches / total) * 100


def build_identity_matrix(alignment):
    """
    Build a pairwise identity matrix from a multiple sequence alignment.

    Args:
        alignment: Bio.Align.MultipleSeqAlignment object

    Returns:
        pandas DataFrame with identity matrix
    """
    n_seqs = len(alignment)
    species_names = [rec.id for rec in alignment]

    # Initialize matrix
    identity_matrix = np.zeros((n_seqs, n_seqs))

    # Calculate pairwise identities
    for i in range(n_seqs):
        for j in range(n_seqs):
            if i == j:
                identity_matrix[i, j] = 100.0  # Self-identity is 100%
            else:
                seq1 = str(alignment[i].seq)
                seq2 = str(alignment[j].seq)
                identity = calculate_pairwise_identity(seq1, seq2)
                identity_matrix[i, j] = identity

    # Create DataFrame
    df = pd.DataFrame(
        identity_matrix,
        index=species_names,
        columns=species_names
    )

    return df


def plot_identity_heatmap(identity_df, output_file="identity_heatmap.png"):
    """
    Create a heatmap visualization of the identity matrix.

    Args:
        identity_df: pandas DataFrame with identity matrix
        output_file: Output filename for the plot
    """
    plt.figure(figsize=(10, 8))

    # Create heatmap with seaborn
    sns.heatmap(
        identity_df,
        annot=True,  # Show values in cells
        fmt=".1f",   # Format as float with 1 decimal
        cmap="YlOrRd",  # Yellow-Orange-Red colormap
        vmin=70,     # Minimum value for color scale (adjust as needed)
        vmax=100,    # Maximum value
        square=True, # Square cells
        linewidths=0.5,
        cbar_kws={'label': 'Sequence Identity (%)'}
    )

    plt.title("COL1A1 Pairwise Sequence Identity Matrix", fontsize=14, fontweight='bold')
    plt.xlabel("Species", fontsize=12)
    plt.ylabel("Species", fontsize=12)
    plt.xticks(rotation=45, ha='right')
    plt.yticks(rotation=0)
    plt.tight_layout()

    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f"✓ Saved identity heatmap to {output_file}", file=sys.stderr)


def print_summary_stats(identity_df):
    """
    Print summary statistics from the identity matrix.

    Args:
        identity_df: pandas DataFrame with identity matrix
    """
    # Get upper triangle (excluding diagonal)
    mask = np.triu(np.ones_like(identity_df, dtype=bool), k=1)
    upper_triangle = identity_df.where(mask)

    print("\n" + "="*60, file=sys.stderr)
    print("PAIRWISE IDENTITY SUMMARY STATISTICS", file=sys.stderr)
    print("="*60, file=sys.stderr)

    # Overall statistics
    all_values = upper_triangle.values[~np.isnan(upper_triangle.values)]
    print(f"\nOverall identity range: {all_values.min():.2f}% - {all_values.max():.2f}%", file=sys.stderr)
    print(f"Mean pairwise identity: {all_values.mean():.2f}%", file=sys.stderr)
    print(f"Median pairwise identity: {np.median(all_values):.2f}%", file=sys.stderr)
    print(f"Standard deviation: {all_values.std():.2f}%", file=sys.stderr)

    # Most similar pair
    max_val = upper_triangle.max().max()
    max_pair = upper_triangle.stack().idxmax()
    print(f"\nMost similar pair: {max_pair[0]} - {max_pair[1]} ({max_val:.2f}%)", file=sys.stderr)

    # Least similar pair
    min_val = upper_triangle.min().min()
    min_pair = upper_triangle.stack().idxmin()
    print(f"Least similar pair: {min_pair[0]} - {min_pair[1]} ({min_val:.2f}%)", file=sys.stderr)

    # Average identity for each species
    print("\nAverage identity to other species:", file=sys.stderr)
    for species in identity_df.index:
        # Exclude self-comparison
        other_species = [s for s in identity_df.index if s != species]
        avg_identity = identity_df.loc[species, other_species].mean()
        print(f"  {species:15s}: {avg_identity:.2f}%", file=sys.stderr)

    print("="*60 + "\n", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(
        description="Calculate pairwise sequence identity matrix from aligned COL1A1 sequences"
    )
    parser.add_argument(
        "--alignment",
        required=True,
        help="Input alignment file (FASTA format)"
    )
    parser.add_argument(
        "--output-matrix",
        default="identity_matrix.csv",
        help="Output CSV file for identity matrix"
    )
    parser.add_argument(
        "--output-plot",
        default="identity_heatmap.png",
        help="Output PNG file for heatmap visualization"
    )

    args = parser.parse_args()

    print(f"Reading alignment from {args.alignment}...", file=sys.stderr)
    alignment = AlignIO.read(args.alignment, "fasta")
    print(f"✓ Loaded alignment with {len(alignment)} sequences", file=sys.stderr)

    print("Calculating pairwise identity matrix...", file=sys.stderr)
    identity_df = build_identity_matrix(alignment)
    print("✓ Calculated all pairwise identities", file=sys.stderr)

    # Save matrix to CSV
    identity_df.to_csv(args.output_matrix)
    print(f"✓ Saved identity matrix to {args.output_matrix}", file=sys.stderr)

    # Create heatmap
    plot_identity_heatmap(identity_df, args.output_plot)

    # Print summary statistics
    print_summary_stats(identity_df)

    print("\nSUCCESS: Identity matrix analysis complete", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
