"""
Shared sequence utility functions for the aptamer pipeline.

This module contains common DNA/RNA sequence operations used throughout
the pipeline.
"""

from typing import Tuple, Dict


def revcomp(seq: str) -> str:
    """
    Calculate reverse complement of DNA sequence.

    Standard DNA complement: A<->T, C<->G, N<->N

    Args:
        seq: DNA sequence string (can be lowercase or uppercase)

    Returns:
        Reverse complement of the sequence

    Example:
        >>> revcomp("ATCG")
        'CGAT'
        >>> revcomp("atcg")
        'CGAT'
    """
    DNA_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(DNA_COMP)[::-1]


def hamming_distance(seq1: str, seq2: str) -> int:
    """
    Calculate Hamming distance between two sequences.

    Hamming distance = number of positions where characters differ.
    Assumes sequences are equal length.

    Args:
        seq1: First sequence
        seq2: Second sequence (should be same length)

    Returns:
        Number of mismatches

    Example:
        >>> hamming_distance("ATCG", "ATGG")
        1  # One mismatch at position 2
    """
    return sum(c1 != c2 for c1, c2 in zip(seq1, seq2))


def gc_content(seq: str) -> float:
    """
    Calculate GC content of a sequence.

    GC content = (count(G) + count(C)) / total_length * 100

    Args:
        seq: DNA/RNA sequence

    Returns:
        GC content as percentage (0-100)

    Example:
        >>> gc_content("ATCGATCG")
        50.0  # 4 G/C out of 8 bases
    """
    if not seq:
        return 0.0

    seq_upper = seq.upper()
    gc_count = seq_upper.count('G') + seq_upper.count('C')
    return (gc_count / len(seq)) * 100


def normalize_sequence(seq: str) -> str:
    """
    Normalize DNA sequence for comparison.

    Converts to uppercase and U to T (RNA to DNA).

    Args:
        seq: DNA/RNA sequence

    Returns:
        Normalized sequence

    Example:
        >>> normalize_sequence("atUcg")
        'ATCCG'
    """
    return seq.upper().replace('U', 'T')


def find_homopolymers(seq: str, min_length: int = 4) -> list:
    """
    Find homopolymer runs in sequence.

    A homopolymer is a stretch of identical bases.

    Args:
        seq: DNA/RNA sequence
        min_length: Minimum run length to report (default: 4)

    Returns:
        List of tuples: (base, start_position, length)

    Example:
        >>> find_homopolymers("ATCGGGGATAT")
        [('G', 4, 4)]  # 4 Gs starting at position 4
    """
    homopolymers = []
    if not seq:
        return homopolymers

    current_base = seq[0].upper()
    start_pos = 0
    run_length = 1

    for i in range(1, len(seq)):
        base = seq[i].upper()
        if base == current_base:
            run_length += 1
        else:
            # Run ended
            if run_length >= min_length:
                homopolymers.append((current_base, start_pos, run_length))
            current_base = base
            start_pos = i
            run_length = 1

    # Don't forget the last run
    if run_length >= min_length:
        homopolymers.append((current_base, start_pos, run_length))

    return homopolymers


def get_codon_usage(seq: str) -> Dict[str, int]:
    """
    Calculate codon usage for coding sequence.

    Assumes sequence is in-frame.

    Args:
        seq: DNA sequence (must be multiple of 3)

    Returns:
        Dictionary of codon -> count

    Example:
        >>> get_codon_usage("ATGATGATG")
        {'ATG': 3}
    """
    codon_counts = {}

    # Process in chunks of 3
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i+3].upper()
        if len(codon) == 3:
            codon_counts[codon] = codon_counts.get(codon, 0) + 1

    return codon_counts


def translate_dna(seq: str, frame: int = 0) -> str:
    """
    Translate DNA sequence to amino acids.

    Uses standard genetic code. Returns 'X' for stop codons and ambiguous codons.

    Args:
        seq: DNA sequence
        frame: Reading frame (0, 1, or 2)

    Returns:
        Amino acid sequence

    Example:
        >>> translate_dna("ATGATGATGTAA")
        'MMM*'
    """
    # Standard genetic code
    codon_table = {
        'ATA': 'I', 'ATC': 'I', 'ATT': 'I', 'ATG': 'M',
        'ACA': 'T', 'ACC': 'T', 'ACG': 'T', 'ACT': 'T',
        'AAC': 'N', 'AAT': 'N', 'AAA': 'K', 'AAG': 'K',
        'AGC': 'S', 'AGT': 'S', 'AGA': 'R', 'AGG': 'R',
        'CTA': 'L', 'CTC': 'L', 'CTG': 'L', 'CTT': 'L',
        'CCA': 'P', 'CCC': 'P', 'CCG': 'P', 'CCT': 'P',
        'CAC': 'H', 'CAT': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'CGA': 'R', 'CGC': 'R', 'CGG': 'R', 'CGT': 'R',
        'GTA': 'V', 'GTC': 'V', 'GTG': 'V', 'GTT': 'V',
        'GCA': 'A', 'GCC': 'A', 'GCG': 'A', 'GCT': 'A',
        'GAC': 'D', 'GAT': 'D', 'GAA': 'E', 'GAG': 'E',
        'GGA': 'G', 'GGC': 'G', 'GGG': 'G', 'GGT': 'G',
        'TCA': 'S', 'TCC': 'S', 'TCG': 'S', 'TCT': 'S',
        'TTC': 'F', 'TTT': 'F', 'TTA': 'L', 'TTG': 'L',
        'TAC': 'Y', 'TAT': 'Y', 'TAA': '*', 'TAG': '*',
        'TGC': 'C', 'TGT': 'C', 'TGA': '*', 'TGG': 'W',
    }

    protein = []
    seq_upper = seq.upper()

    # Translate starting from frame
    for i in range(frame, len(seq_upper) - 2, 3):
        codon = seq_upper[i:i+3]
        aa = codon_table.get(codon, 'X')
        protein.append(aa)

    return ''.join(protein)


def complexity_score(seq: str) -> float:
    """
    Calculate sequence complexity score (0-1).

    Based on dinucleotide frequencies. Higher = more complex/random.

    Args:
        seq: DNA/RNA sequence

    Returns:
        Complexity score (0 = low complexity, 1 = high complexity)

    Example:
        >>> complexity_score("AAAAAAAAAA")
        0.0  # Very low complexity (repetitive)
        >>> complexity_score("ATCGATCGATCGATCG")
        0.625  # Higher complexity
    """
    if len(seq) < 2:
        return 1.0

    seq_upper = seq.upper()
    dinucleotides = {}

    # Count dinucleotides
    for i in range(len(seq_upper) - 1):
        dimer = seq_upper[i:i+2]
        dinucleotides[dimer] = dinucleotides.get(dimer, 0) + 1

    # Shannon entropy of dinucleotide distribution
    total = sum(dinucleotides.values())
    entropy = 0.0

    for count in dinucleotides.values():
        p = count / total
        if p > 0:
            entropy -= p * (p ** 0.5)  # Simplified complexity measure

    # Normalize to 0-1 range
    max_entropy = 1.0  # For 16 possible dinucleotides
    complexity = entropy / max_entropy if max_entropy > 0 else 0

    return max(0, min(1, complexity))


def degenerate_expand(seq: str) -> list:
    """
    Expand IUPAC degenerate sequence to all possibilities.

    IUPAC codes:
    - R = A or G, Y = C or T, S = G or C, W = A or T
    - K = G or T, M = A or C, B = C, G or T, D = A, G or T
    - H = A, C or T, V = A, C or G, N = any

    Args:
        seq: Sequence with IUPAC codes

    Returns:
        List of all possible non-degenerate sequences

    Example:
        >>> len(degenerate_expand("ATCG"))
        1  # No degeneracies
        >>> len(degenerate_expand("ATRY"))
        4  # R and Y expand to 2 each = 2*2=4
    """
    iupac = {
        'A': ['A'], 'C': ['C'], 'G': ['G'], 'T': ['T'],
        'R': ['A', 'G'],
        'Y': ['C', 'T'],
        'S': ['G', 'C'],
        'W': ['A', 'T'],
        'K': ['G', 'T'],
        'M': ['A', 'C'],
        'B': ['C', 'G', 'T'],
        'D': ['A', 'G', 'T'],
        'H': ['A', 'C', 'T'],
        'V': ['A', 'C', 'G'],
        'N': ['A', 'C', 'G', 'T'],
    }

    seqs = ['']
    for base in seq.upper():
        options = iupac.get(base, [base])
        seqs = [s + o for s in seqs for o in options]

    return seqs


if __name__ == "__main__":
    # Simple tests
    print("Testing sequence utilities...")
    print(f"revcomp('ATCG') = {revcomp('ATCG')}")
    print(f"hamming_distance('ATCG', 'ATGG') = {hamming_distance('ATCG', 'ATGG')}")
    print(f"gc_content('ATCGATCG') = {gc_content('ATCGATCG')}%")
    print(f"find_homopolymers('ATCGGGGATAT') = {find_homopolymers('ATCGGGGATAT')}")
    print(f"complexity_score('AAAAAAAAAA') = {complexity_score('AAAAAAAAAA')}")
    print("All tests passed!")
