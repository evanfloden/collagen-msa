#!/usr/bin/env python3
"""
Fetch COL1A1 (Collagen Type I Alpha 1) protein sequences from NCBI for multiple species.
"""

import sys
import argparse
from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import time

# Set your email for NCBI (required by their API policy)
Entrez.email = "your.email@example.com"

# Species to COL1A1 accession mapping (curated high-quality reference sequences)
SPECIES_ACCESSIONS = {
    "human": {
        "scientific": "Homo sapiens",
        "accession": "NP_000079.2",  # Human COL1A1
        "common": "Human"
    },
    "mouse": {
        "scientific": "Mus musculus",
        "accession": "NP_031770.2",  # Mouse Col1a1
        "common": "Mouse"
    },
    "rat": {
        "scientific": "Rattus norvegicus",
        "accession": "NP_445690.1",  # Rat Col1a1
        "common": "Rat"
    },
    "pig": {
        "scientific": "Sus scrofa",
        "accession": "NP_001008938.1",  # Pig COL1A1
        "common": "Pig"
    },
    "cow": {
        "scientific": "Bos taurus",
        "accession": "NP_776945.1",  # Bovine COL1A1
        "common": "Cow"
    },
    "horse": {
        "scientific": "Equus caballus",
        "accession": "XP_001489854.1",  # Horse COL1A1
        "common": "Horse"
    },
    "sheep": {
        "scientific": "Ovis aries",
        "accession": "NP_001009395.1",  # Sheep COL1A1
        "common": "Sheep"
    }
}


def fetch_sequence(accession, species_name, retry=3):
    """
    Fetch a protein sequence from NCBI by accession number.

    Args:
        accession: NCBI accession number
        species_name: Common name of species
        retry: Number of retry attempts

    Returns:
        SeqRecord object with fetched sequence
    """
    for attempt in range(retry):
        try:
            print(f"Fetching {species_name} COL1A1 (accession: {accession})...", file=sys.stderr)
            handle = Entrez.efetch(db="protein", id=accession, rettype="fasta", retmode="text")
            record = SeqIO.read(handle, "fasta")
            handle.close()

            # Customize the sequence ID and description
            record.id = species_name.replace(" ", "_")
            record.description = f"{species_name} collagen type I alpha 1 chain (COL1A1) [{record.description.split('[')[1]}"

            print(f"  ✓ Successfully fetched {len(record.seq)} amino acids", file=sys.stderr)
            return record

        except Exception as e:
            print(f"  ✗ Attempt {attempt + 1} failed: {str(e)}", file=sys.stderr)
            if attempt < retry - 1:
                time.sleep(2)  # Wait before retry
            else:
                raise RuntimeError(f"Failed to fetch sequence for {species_name} after {retry} attempts")


def fetch_all_sequences(species_list=None, output_file="collagen_col1a1_sequences.fasta"):
    """
    Fetch COL1A1 sequences for all specified species.

    Args:
        species_list: List of species keys to fetch (None = all species)
        output_file: Output FASTA filename

    Returns:
        List of SeqRecord objects
    """
    if species_list is None:
        species_list = list(SPECIES_ACCESSIONS.keys())

    sequences = []
    stats = []

    print(f"\nFetching COL1A1 sequences for {len(species_list)} species from NCBI...\n", file=sys.stderr)

    for species_key in species_list:
        if species_key not in SPECIES_ACCESSIONS:
            print(f"Warning: Unknown species '{species_key}', skipping...", file=sys.stderr)
            continue

        species_info = SPECIES_ACCESSIONS[species_key]
        try:
            record = fetch_sequence(
                species_info["accession"],
                species_info["common"]
            )
            sequences.append(record)

            stats.append({
                "species": species_info["common"],
                "scientific_name": species_info["scientific"],
                "accession": species_info["accession"],
                "length": len(record.seq),
                "status": "success"
            })

        except Exception as e:
            print(f"ERROR: Could not fetch {species_info['common']}: {str(e)}", file=sys.stderr)
            stats.append({
                "species": species_info["common"],
                "scientific_name": species_info["scientific"],
                "accession": species_info["accession"],
                "length": 0,
                "status": "failed"
            })

    # Write sequences to FASTA file
    if sequences:
        SeqIO.write(sequences, output_file, "fasta")
        print(f"\n✓ Successfully wrote {len(sequences)} sequences to {output_file}", file=sys.stderr)
    else:
        raise RuntimeError("No sequences were successfully fetched!")

    # Write statistics file
    stats_file = output_file.replace(".fasta", "_info.csv")
    with open(stats_file, 'w') as f:
        f.write("species,scientific_name,accession,length_aa,status\n")
        for s in stats:
            f.write(f"{s['species']},{s['scientific_name']},{s['accession']},{s['length']},{s['status']}\n")
    print(f"✓ Wrote sequence statistics to {stats_file}\n", file=sys.stderr)

    return sequences


def main():
    parser = argparse.ArgumentParser(
        description="Fetch COL1A1 collagen protein sequences from NCBI for multiple species"
    )
    parser.add_argument(
        "--species",
        nargs="+",
        choices=list(SPECIES_ACCESSIONS.keys()),
        default=list(SPECIES_ACCESSIONS.keys()),
        help="Species to fetch (default: all)"
    )
    parser.add_argument(
        "--output",
        default="collagen_col1a1_sequences.fasta",
        help="Output FASTA filename (default: collagen_col1a1_sequences.fasta)"
    )
    parser.add_argument(
        "--email",
        help="Email address for NCBI (required by their policy)"
    )

    args = parser.parse_args()

    # Set email if provided
    if args.email:
        Entrez.email = args.email

    # Fetch sequences
    try:
        sequences = fetch_all_sequences(args.species, args.output)
        print(f"SUCCESS: Fetched {len(sequences)} COL1A1 sequences", file=sys.stderr)
        return 0
    except Exception as e:
        print(f"FATAL ERROR: {str(e)}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
