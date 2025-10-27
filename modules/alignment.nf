// Alternative alignment module for environments without Clustal Omega

process PYTHON_MSA {
    publishDir "${params.outdir}/alignment", mode: params.publish_mode
    
    input:
    path sequences
    
    output:
    path "*.aln", emit: alignment
    path "*.fasta", emit: alignment_fasta  
    path "alignment_info.txt"
    
    script:
    """
    # Python-based multiple sequence alignment using Biopython
    python3 << 'EOF'
import re
import itertools
from typing import List, Tuple, Dict

def read_fasta(filename: str) -> List[Tuple[str, str]]:
    """Read FASTA file and return list of (header, sequence) tuples."""
    with open(filename, 'r') as f:
        content = f.read()
    
    sequences = re.split(r'>([^\n]+)', content)[1:]
    return [(sequences[i], sequences[i+1].replace('\n', '').replace(' ', '')) 
            for i in range(0, len(sequences), 2)]

def simple_pairwise_alignment(seq1: str, seq2: str, match: int = 2, mismatch: int = -1, gap: int = -1) -> Tuple[str, str, int]:
    """Simple pairwise alignment using dynamic programming (Needleman-Wunsch)."""
    m, n = len(seq1), len(seq2)
    
    # Initialize scoring matrix
    score = [[0] * (n + 1) for _ in range(m + 1)]
    
    # Initialize gap penalties
    for i in range(m + 1):
        score[i][0] = i * gap
    for j in range(n + 1):
        score[0][j] = j * gap
    
    # Fill scoring matrix
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            match_score = score[i-1][j-1] + (match if seq1[i-1] == seq2[j-1] else mismatch)
            delete_score = score[i-1][j] + gap
            insert_score = score[i][j-1] + gap
            score[i][j] = max(match_score, delete_score, insert_score)
    
    # Traceback to get alignment
    align1, align2 = "", ""
    i, j = m, n
    
    while i > 0 or j > 0:
        if i > 0 and j > 0 and score[i][j] == score[i-1][j-1] + (match if seq1[i-1] == seq2[j-1] else mismatch):
            align1 = seq1[i-1] + align1
            align2 = seq2[j-1] + align2
            i, j = i-1, j-1
        elif i > 0 and score[i][j] == score[i-1][j] + gap:
            align1 = seq1[i-1] + align1
            align2 = "-" + align2
            i -= 1
        else:
            align1 = "-" + align1
            align2 = seq2[j-1] + align2
            j -= 1
    
    return align1, align2, score[m][n]

def progressive_msa(sequences: List[Tuple[str, str]]) -> Dict[str, str]:
    """Simple progressive multiple sequence alignment."""
    if len(sequences) < 2:
        return {seq[0]: seq[1] for seq in sequences}
    
    # Start with first two sequences
    headers = [seq[0] for seq in sequences]
    seqs = [seq[1] for seq in sequences]
    
    # Align first two sequences
    aligned1, aligned2, _ = simple_pairwise_alignment(seqs[0], seqs[1])
    
    # Build alignment dictionary
    alignment = {headers[0]: aligned1, headers[1]: aligned2}
    
    # Progressively add remaining sequences
    for i in range(2, len(sequences)):
        # Align new sequence to consensus of existing alignment
        consensus = ""
        align_length = len(aligned1)
        
        # Create simple consensus (most common residue at each position)
        for pos in range(align_length):
            residues = [alignment[h][pos] for h in alignment.keys() if alignment[h][pos] != '-']
            if residues:
                consensus += max(set(residues), key=residues.count)
            else:
                consensus += '-'
        
        # Align new sequence to consensus
        new_aligned, consensus_aligned, _ = simple_pairwise_alignment(seqs[i], consensus)
        
        # Update all sequences in alignment to match new length
        if len(consensus_aligned) > align_length:
            # Need to insert gaps in existing sequences
            gap_positions = [j for j, c in enumerate(consensus_aligned) if c == '-']
            
            for header in alignment.keys():
                old_seq = alignment[header]
                new_seq = ""
                old_pos = 0
                
                for j in range(len(consensus_aligned)):
                    if j in gap_positions:
                        new_seq += '-'
                    else:
                        if old_pos < len(old_seq):
                            new_seq += old_seq[old_pos]
                            old_pos += 1
                        else:
                            new_seq += '-'
                
                alignment[header] = new_seq
        
        # Add new sequence to alignment
        alignment[headers[i]] = new_aligned
    
    return alignment

def calculate_identity_matrix(alignment: Dict[str, str]) -> Dict[Tuple[str, str], float]:
    """Calculate pairwise sequence identity matrix."""
    identities = {}
    headers = list(alignment.keys())
    
    for i, header1 in enumerate(headers):
        for j, header2 in enumerate(headers):
            if i <= j:
                seq1, seq2 = alignment[header1], alignment[header2]
                identical = sum(1 for a, b in zip(seq1, seq2) if a == b and a != '-')
                aligned_positions = sum(1 for a, b in zip(seq1, seq2) if a != '-' and b != '-')
                
                if aligned_positions > 0:
                    identity = (identical / aligned_positions) * 100
                else:
                    identity = 0.0
                
                identities[(header1, header2)] = identity
                identities[(header2, header1)] = identity
    
    return identities

# Main execution
print("Starting Python-based multiple sequence alignment...")

# Read sequences
seq_data = read_fasta('$sequences')
print(f"Found {len(seq_data)} sequences")

# Perform multiple sequence alignment
alignment = progressive_msa(seq_data)

# Write alignment in Clustal format
with open('collagen_alignment.aln', 'w') as f:
    f.write("CLUSTAL W (Python Implementation)\\n\\n")
    
    # Write sequences in blocks
    block_size = 60
    max_name_len = max(len(header.split()[0][:15]) for header in alignment.keys())
    
    align_length = len(list(alignment.values())[0])
    for start in range(0, align_length, block_size):
        end = min(start + block_size, align_length)
        
        for header in alignment.keys():
            name = header.split()[0][:15]  # Short name
            seq_block = alignment[header][start:end]
            f.write(f"{name:<{max_name_len}} {seq_block}\\n")
        
        f.write("\\n")

# Write alignment in FASTA format
with open('collagen_alignment.fasta', 'w') as f:
    for header, seq in alignment.items():
        f.write(f">{header}\\n")
        # Write sequence in 80-character lines
        for i in range(0, len(seq), 80):
            f.write(f"{seq[i:i+80]}\\n")

# Calculate statistics
identities = calculate_identity_matrix(alignment)

# Write alignment information
with open('alignment_info.txt', 'w') as f:
    f.write("=== Collagen Type I Multiple Sequence Alignment ===\\n")
    f.write("Tool: Python Progressive MSA\\n")
    f.write(f"Input sequences: $sequences\\n")
    f.write(f"Date: $(date)\\n")
    f.write("\\n")
    f.write(f"Alignment length: {len(list(alignment.values())[0])} positions\\n")
    f.write(f"Number of sequences: {len(alignment)}\\n")
    f.write("\\n")
    f.write("Pairwise identity matrix:\\n")
    
    # Write identity matrix
    headers = list(alignment.keys())
    short_names = [h.split()[0][:10] for h in headers]
    
    f.write("Species\\t" + "\\t".join(short_names) + "\\n")
    
    for i, header1 in enumerate(headers):
        short_name1 = short_names[i]
        f.write(f"{short_name1}")
        
        for j, header2 in enumerate(headers):
            if i <= j:
                identity = identities[(header1, header2)]
                f.write(f"\\t{identity:.1f}%")
            else:
                f.write("\\t-")
        f.write("\\n")
    
    f.write("\\n")
    f.write("Alignment completed successfully!\\n")

print("Python-based alignment completed!")
EOF
    """
}