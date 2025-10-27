#!/usr/bin/env python3
"""
Analyze conservation patterns in COL1A1 multiple sequence alignment.
Identifies conserved regions, variable regions, and collagen-specific motifs.
"""

import sys
import argparse
import pandas as pd
import numpy as np
from Bio import AlignIO
import matplotlib.pyplot as plt
import seaborn as sns
import re


def calculate_conservation_score(column):
    """
    Calculate conservation score for an alignment column.

    Args:
        column: List of amino acids at a position

    Returns:
        Conservation score (0-1, where 1 = 100% conserved)
    """
    # Remove gaps
    no_gaps = [aa for aa in column if aa != '-']

    if len(no_gaps) == 0:
        return 0.0

    # Calculate frequency of most common amino acid
    from collections import Counter
    counts = Counter(no_gaps)
    most_common_count = counts.most_common(1)[0][1]

    return most_common_count / len(no_gaps)


def analyze_alignment_conservation(alignment):
    """
    Analyze conservation across the entire alignment.

    Args:
        alignment: Bio.Align.MultipleSeqAlignment object

    Returns:
        pandas DataFrame with per-position conservation scores
    """
    alignment_length = alignment.get_alignment_length()
    n_sequences = len(alignment)

    conservation_scores = []
    consensus_seq = []
    gap_frequencies = []

    for i in range(alignment_length):
        # Get column (all amino acids at position i)
        column = [str(record.seq[i]) for record in alignment]

        # Calculate conservation
        score = calculate_conservation_score(column)
        conservation_scores.append(score)

        # Get consensus amino acid (most common, excluding gaps)
        no_gaps = [aa for aa in column if aa != '-']
        if no_gaps:
            from collections import Counter
            consensus = Counter(no_gaps).most_common(1)[0][0]
        else:
            consensus = '-'
        consensus_seq.append(consensus)

        # Calculate gap frequency
        gap_freq = column.count('-') / len(column)
        gap_frequencies.append(gap_freq)

    # Create DataFrame
    df = pd.DataFrame({
        'position': range(1, alignment_length + 1),
        'conservation_score': conservation_scores,
        'consensus_aa': consensus_seq,
        'gap_frequency': gap_frequencies
    })

    return df


def identify_conserved_regions(conservation_df, min_score=0.9, min_length=10):
    """
    Identify highly conserved regions in the alignment.

    Args:
        conservation_df: DataFrame with conservation scores
        min_score: Minimum conservation score threshold
        min_length: Minimum length of conserved region

    Returns:
        List of conserved regions (start, end, avg_score)
    """
    conserved_positions = conservation_df[conservation_df['conservation_score'] >= min_score]['position'].tolist()

    if not conserved_positions:
        return []

    # Find continuous regions
    regions = []
    current_start = conserved_positions[0]
    current_end = conserved_positions[0]

    for pos in conserved_positions[1:]:
        if pos == current_end + 1:
            current_end = pos
        else:
            # Save previous region if long enough
            if current_end - current_start + 1 >= min_length:
                region_scores = conservation_df[
                    (conservation_df['position'] >= current_start) &
                    (conservation_df['position'] <= current_end)
                ]['conservation_score']
                avg_score = region_scores.mean()
                regions.append((current_start, current_end, avg_score))

            current_start = pos
            current_end = pos

    # Don't forget the last region
    if current_end - current_start + 1 >= min_length:
        region_scores = conservation_df[
            (conservation_df['position'] >= current_start) &
            (conservation_df['position'] <= current_end)
        ]['conservation_score']
        avg_score = region_scores.mean()
        regions.append((current_start, current_end, avg_score))

    return regions


def identify_glycine_repeats(consensus_sequence):
    """
    Identify Gly-X-Y collagen repeat motifs.

    Args:
        consensus_sequence: Consensus amino acid sequence

    Returns:
        List of (start, end) tuples for Gly-X-Y regions
    """
    # Collagen has Gly-X-Y repeats where Gly appears every 3rd position
    sequence = ''.join(consensus_sequence)
    gxy_regions = []

    # Look for stretches where Gly appears every 3 positions
    i = 0
    while i < len(sequence) - 9:  # Need at least 3 Gly-X-Y repeats
        # Check if Gly appears at positions i, i+3, i+6, i+9
        if all(sequence[i+j*3] == 'G' for j in range(4) if i+j*3 < len(sequence)):
            # Found start of Gly-X-Y repeat
            start = i
            end = i
            # Extend as long as Gly pattern continues
            while end + 3 < len(sequence) and sequence[end+3] == 'G':
                end += 3
            if end - start >= 9:  # At least 3 repeats
                gxy_regions.append((start + 1, end + 1))  # Convert to 1-based
                i = end + 1
            else:
                i += 1
        else:
            i += 1

    return gxy_regions


def plot_conservation(conservation_df, conserved_regions, output_file="conservation_plot.png"):
    """
    Create conservation plot with annotations.

    Args:
        conservation_df: DataFrame with conservation scores
        conserved_regions: List of highly conserved regions
        output_file: Output filename
    """
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 8), height_ratios=[3, 1])

    # Plot 1: Conservation score
    ax1.plot(conservation_df['position'], conservation_df['conservation_score'],
             color='steelblue', linewidth=0.8, alpha=0.7)
    ax1.fill_between(conservation_df['position'], conservation_df['conservation_score'],
                      alpha=0.3, color='steelblue')

    # Highlight conserved regions
    for start, end, avg_score in conserved_regions:
        ax1.axvspan(start, end, alpha=0.2, color='green', label='Highly conserved' if start == conserved_regions[0][0] else "")

    ax1.axhline(y=0.9, color='red', linestyle='--', linewidth=1, alpha=0.5, label='90% conservation threshold')
    ax1.set_ylabel('Conservation Score', fontsize=12)
    ax1.set_title('COL1A1 Sequence Conservation Analysis', fontsize=14, fontweight='bold')
    ax1.set_xlim(conservation_df['position'].min(), conservation_df['position'].max())
    ax1.set_ylim(0, 1.05)
    ax1.legend(loc='upper right')
    ax1.grid(True, alpha=0.3)

    # Plot 2: Gap frequency
    ax2.fill_between(conservation_df['position'], conservation_df['gap_frequency'],
                     alpha=0.5, color='orange')
    ax2.set_xlabel('Alignment Position', fontsize=12)
    ax2.set_ylabel('Gap Frequency', fontsize=10)
    ax2.set_xlim(conservation_df['position'].min(), conservation_df['position'].max())
    ax2.set_ylim(0, 1.0)
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f"✓ Saved conservation plot to {output_file}", file=sys.stderr)


def write_conservation_report(conservation_df, conserved_regions, gxy_regions, output_file="conservation_report.txt"):
    """Write text report with conservation analysis."""
    with open(output_file, 'w') as f:
        f.write("="*70 + "\n")
        f.write("COL1A1 CONSERVATION ANALYSIS REPORT\n")
        f.write("="*70 + "\n\n")

        # Overall statistics
        f.write("OVERALL STATISTICS:\n")
        f.write(f"  Alignment length: {len(conservation_df)} positions\n")
        f.write(f"  Mean conservation: {conservation_df['conservation_score'].mean():.3f}\n")
        f.write(f"  Median conservation: {conservation_df['conservation_score'].median():.3f}\n")
        f.write(f"  Positions with >90% conservation: {(conservation_df['conservation_score'] >= 0.9).sum()}\n")
        f.write(f"  Positions with <70% conservation: {(conservation_df['conservation_score'] < 0.7).sum()}\n")
        f.write(f"  Mean gap frequency: {conservation_df['gap_frequency'].mean():.3f}\n\n")

        # Conserved regions
        f.write(f"HIGHLY CONSERVED REGIONS (>90% identity, min 10 positions):\n")
        f.write(f"  Total regions found: {len(conserved_regions)}\n\n")
        for i, (start, end, avg_score) in enumerate(conserved_regions, 1):
            length = end - start + 1
            f.write(f"  Region {i}: positions {start}-{end} (length={length}), avg score={avg_score:.3f}\n")

        # Gly-X-Y repeats
        f.write(f"\nCOLLAGEN GLY-X-Y REPEAT MOTIFS:\n")
        f.write(f"  Total Gly-X-Y regions found: {len(gxy_regions)}\n\n")
        for i, (start, end) in enumerate(gxy_regions, 1):
            length = end - start + 1
            f.write(f"  Gly-X-Y region {i}: positions {start}-{end} (length={length})\n")

        f.write("\n" + "="*70 + "\n")

    print(f"✓ Saved conservation report to {output_file}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(
        description="Analyze conservation patterns in COL1A1 multiple sequence alignment"
    )
    parser.add_argument("--alignment", required=True, help="Input alignment file (FASTA)")
    parser.add_argument("--output-csv", default="conservation_scores.csv", help="Output CSV file")
    parser.add_argument("--output-plot", default="conservation_plot.png", help="Output plot file")
    parser.add_argument("--output-report", default="conservation_report.txt", help="Output text report")

    args = parser.parse_args()

    print(f"Reading alignment from {args.alignment}...", file=sys.stderr)
    alignment = AlignIO.read(args.alignment, "fasta")
    print(f"✓ Loaded alignment with {len(alignment)} sequences, length {alignment.get_alignment_length()}", file=sys.stderr)

    print("Calculating conservation scores...", file=sys.stderr)
    conservation_df = analyze_alignment_conservation(alignment)
    print("✓ Calculated conservation for all positions", file=sys.stderr)

    print("Identifying conserved regions...", file=sys.stderr)
    conserved_regions = identify_conserved_regions(conservation_df)
    print(f"✓ Found {len(conserved_regions)} highly conserved regions", file=sys.stderr)

    print("Identifying Gly-X-Y collagen repeat motifs...", file=sys.stderr)
    gxy_regions = identify_glycine_repeats(conservation_df['consensus_aa'].tolist())
    print(f"✓ Found {len(gxy_regions)} Gly-X-Y repeat regions", file=sys.stderr)

    # Save outputs
    conservation_df.to_csv(args.output_csv, index=False)
    print(f"✓ Saved conservation scores to {args.output_csv}", file=sys.stderr)

    plot_conservation(conservation_df, conserved_regions, args.output_plot)
    write_conservation_report(conservation_df, conserved_regions, gxy_regions, args.output_report)

    print("\nSUCCESS: Conservation analysis complete", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
