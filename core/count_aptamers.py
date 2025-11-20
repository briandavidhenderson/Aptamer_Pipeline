#!/usr/bin/env python3
"""
count_aptamers.py - Sequence Abundance Counting and Ranking Module

This module implements sequence counting and normalization for aptamer libraries.

ALGORITHM OVERVIEW:
    This tool processes sequencing reads and produces a ranked list of unique
    sequences with abundance metrics.

    1. Read Processing: Loads sequences from FASTQ (raw reads) or FASTA files
       (including synthetic data with embedded abundance information).

    2. Abundance Counting: Counts how many times each unique sequence appears.
       For real data (FASTQ), this is the read count. For synthetic data (FASTA),
       abundance can be embedded in the header as "abundance=N".

    3. Ranking: Sequences are sorted by abundance (most abundant first).

    4. Normalization: Calculates reads per million (RPM):
       RPM = (count / total_reads) * 1,000,000
       This allows comparison of abundance across different sequencing runs.

    5. Output: Generates FASTAptamer-format FASTA with formatted headers.

INPUT REQUIREMENTS:
    - FASTQ or FASTA file (can be gzip compressed)
    - Minimum sequence length filter (default: 20 bp)

OUTPUT FORMAT:
    >RANK-{rank}-READS-{count}-RPM-{rpm:.2f}
    {sequence}

USAGE EXAMPLES:
    # Convert FASTQ to ranked FASTA (basic)
    python count_aptamers.py input.fastq output.fasta

    # Specify minimum length filter
    python count_aptamers.py input.fastq output.fasta --min-length 30

    # Explicit format specification
    python count_aptamers.py input.fasta output.fasta --input-format fasta

    # Suppress statistics output
    python count_aptamers.py input.fastq output.fasta --quiet

NOTES:
    - RPM normalization enables cross-run comparison
    - FASTA files can have "abundance=N" in header for synthetic data
    - Default minimum length is 20 bp
    - Output is always FASTA format with ranking information
"""

import argparse
import gzip
import os
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, Tuple, Optional, List


def is_gzipped(filepath: str) -> bool:
    """
    Check if file is gzip-compressed.

    Reads first 2 bytes and checks for gzip magic number (0x1f 0x8b).

    Args:
        filepath: Path to file

    Returns:
        True if file is gzipped, False otherwise
    """
    try:
        with open(filepath, 'rb') as f:
            return f.read(2) == b'\x1f\x8b'
    except:
        return False


def detect_file_format(filepath: str) -> str:
    """
    Auto-detect file format (FASTQ or FASTA).

    Reads first few lines to identify format:
        - FASTQ: @header, sequence, +, quality (4-line format)
        - FASTA: >header, sequence (2-line format)

    Args:
        filepath: Path to file (can be gzipped)

    Returns:
        'fastq' or 'fasta'

    Raises:
        ValueError: If format cannot be determined
    """
    if is_gzipped(filepath):
        opener = gzip.open
        mode = 'rt'
    else:
        opener = open
        mode = 'r'

    with opener(filepath, mode) as f:
        # Read up to 4 lines to identify format
        lines = []
        for i, line in enumerate(f):
            lines.append(line.strip())
            if i >= 3:
                break

        # Check FASTQ format: @header, seq, +, quality
        if len(lines) >= 4 and lines[0].startswith('@') and lines[2].startswith('+'):
            return 'fastq'
        # Check FASTA format: >header, sequence
        elif len(lines) >= 1 and lines[0].startswith('>'):
            return 'fasta'
        else:
            raise ValueError(f"Unable to detect file format for {filepath}")


def read_fastq_sequences(filepath: str, min_length: int = 20) -> Counter:
    """
    Read sequences from FASTQ file and count abundances.

    FASTQ Format:
        - Line 1: @header
        - Line 2: sequence
        - Line 3: +
        - Line 4: quality scores

    Each sequence occurrence = 1 read count.

    Args:
        filepath: Path to FASTQ file (can be gzipped)
        min_length: Minimum sequence length to include (default: 20)

    Returns:
        Counter object with sequence->count mapping
    """
    print(f"Reading FASTQ file: {filepath}")

    # Open with appropriate handler
    if is_gzipped(filepath):
        print("  Detected gzipped file")
        opener = gzip.open
        mode = 'rt'
    else:
        opener = open
        mode = 'r'

    sequences = []
    read_count = 0

    with opener(filepath, mode) as f:
        while True:
            # Read 4-line FASTQ record
            header = f.readline().strip()
            if not header:
                break

            sequence = f.readline().strip()
            plus = f.readline().strip()
            quality = f.readline().strip()

            if not sequence or not quality:
                break

            # Filter by minimum length (convert to uppercase for consistency)
            if len(sequence) >= min_length:
                # Normalize: convert U to T (RNA to DNA), uppercase
                normalized_seq = sequence.upper().replace('U', 'T')
                sequences.append(normalized_seq)
                read_count += 1

                # Progress reporting
                if read_count % 100000 == 0:
                    print(f"  Processed {read_count:,} sequences...")

    print(f"  Total sequences read: {len(sequences):,}")

    # Count sequence abundances using Counter (very efficient)
    print("  Counting sequence abundances...")
    seq_counts = Counter(sequences)

    print(f"  Unique sequences: {len(seq_counts):,}")

    return seq_counts


def read_fasta_sequences(filepath: str, min_length: int = 20) -> Counter:
    """
    Read sequences from FASTA file and count abundances.

    FASTA Format:
        - Lines starting with '>': headers
        - Other lines: sequence (can be multi-line)

    Supports synthetic data with embedded abundance:
        >header_with_abundance=1000
        ATCGATCG

    Args:
        filepath: Path to FASTA file (can be gzipped)
        min_length: Minimum sequence length to include (default: 20)

    Returns:
        Counter object with sequence->count mapping
    """
    print(f"Reading FASTA file: {filepath}")

    # Open with appropriate handler
    if is_gzipped(filepath):
        print("  Detected gzipped file")
        opener = gzip.open
        mode = 'rt'
    else:
        opener = open
        mode = 'r'

    seq_counts = Counter()
    read_count = 0

    with opener(filepath, mode) as f:
        header = None
        sequence = ""

        for line in f:
            line = line.strip()
            if not line:
                continue

            if line.startswith('>'):
                # Save previous sequence if we have one
                if header and sequence:
                    if len(sequence) >= min_length:
                        # Parse abundance from header (synthetic data format)
                        abundance = parse_abundance_from_header(header)
                        # Normalize sequence and add to counter
                        normalized_seq = sequence.upper().replace('U', 'T')
                        seq_counts[normalized_seq] += abundance
                        read_count += abundance

                        # Progress reporting
                        if read_count % 100000 == 0:
                            print(f"  Processed {read_count:,} sequences...")

                # Start new sequence
                header = line
                sequence = ""
            else:
                # Accumulate sequence (can be multi-line in FASTA)
                sequence += line

        # Handle last sequence
        if header and sequence:
            if len(sequence) >= min_length:
                abundance = parse_abundance_from_header(header)
                normalized_seq = sequence.upper().replace('U', 'T')
                seq_counts[normalized_seq] += abundance
                read_count += abundance

    print(f"  Total sequences read: {read_count:,}")
    print(f"  Unique sequences: {len(seq_counts):,}")

    return seq_counts


def parse_abundance_from_header(header: str) -> int:
    """
    Parse abundance count from FASTA header.

    For synthetic data, abundance can be encoded in header as:
        >sequence_name abundance=1000
        >sequence_name-abundance-1000

    Args:
        header: FASTA header line

    Returns:
        Abundance count (default: 1 if not found)
    """
    # Look for "abundance=N" pattern (case-insensitive)
    abundance_match = re.search(r'abundance=(\d+)', header, re.IGNORECASE)
    if abundance_match:
        return int(abundance_match.group(1))
    else:
        # Default abundance of 1 for sequences without explicit abundance
        return 1


def calculate_rpm(seq_counts: Counter, total_reads: int) -> Dict[str, float]:
    """
    Calculate reads per million (RPM) for each sequence.

    RPM = (count / total_reads) * 1,000,000

    This normalization allows comparison of abundances across runs with
    different total sequencing depths.

    Args:
        seq_counts: Counter of sequence->count
        total_reads: Total number of reads

    Returns:
        Dictionary of sequence->rpm_value
    """
    rpm_values = {}
    for seq, count in seq_counts.items():
        rpm = (count / total_reads) * 1000000 if total_reads > 0 else 0
        rpm_values[seq] = rpm
    return rpm_values


def write_fastaptamer_fasta(seq_counts: Counter, output_path: str, total_reads: int) -> None:
    """
    Write sequences in FASTAptamer format.

    Output format:
        >RANK-{rank}-READS-{count}-RPM-{rpm:.2f}
        {sequence}

    Sequences are sorted by abundance (highest first).

    Args:
        seq_counts: Counter of sequence->count
        output_path: Output file path
        total_reads: Total number of reads (for RPM calculation)
    """
    print(f"Writing FASTA file: {output_path}")

    # Sort sequences by abundance (descending order)
    sorted_seqs = sorted(seq_counts.items(), key=lambda x: x[1], reverse=True)

    # Calculate RPM for all sequences
    rpm_values = calculate_rpm(seq_counts, total_reads)

    # Write output file
    with open(output_path, 'w') as f:
        for rank, (seq, reads) in enumerate(sorted_seqs, 1):
            rpm = rpm_values[seq]
            # Format header with rank, read count, and RPM
            header = f">RANK-{rank}-READS-{reads}-RPM-{rpm:.2f}"
            f.write(f"{header}\n{seq}\n")

    print(f"  Wrote {len(sorted_seqs):,} sequences")
    print(f"  Total reads: {total_reads:,}")

    rpm_list = list(rpm_values.values())
    if rpm_list:
        print(f"  RPM range: {min(rpm_list):.2f} - {max(rpm_list):.2f}")


def print_summary(seq_counts: Counter, total_reads: int, min_length: int) -> None:
    """
    Print summary statistics about the processed sequences.

    Includes:
        - Total and unique sequence counts
        - Abundance range
        - Number of sequences above various thresholds
        - Top 10 most abundant sequences

    Args:
        seq_counts: Counter of sequence->count
        total_reads: Total number of reads
        min_length: Minimum length filter used
    """
    unique_seqs = len(seq_counts)
    max_abundance = max(seq_counts.values()) if seq_counts else 0
    min_abundance = min(seq_counts.values()) if seq_counts else 0

    # Calculate statistics
    abundances = sorted(seq_counts.values(), reverse=True)

    # Find sequences with abundance >= threshold
    high_abundance_10 = sum(1 for count in abundances if count >= 10)
    high_abundance_100 = sum(1 for count in abundances if count >= 100)
    high_abundance_1000 = sum(1 for count in abundances if count >= 1000)

    print(f"\n" + "="*70)
    print(f"Sequence Counting Summary")
    print(f"="*70)
    print(f"Input file processed successfully")
    print(f"Minimum sequence length: {min_length}")
    print(f"Total reads: {total_reads:,}")
    print(f"Unique sequences: {unique_seqs:,}")
    print(f"Sequence abundance range: {min_abundance} - {max_abundance}")
    print(f"")
    print(f"High abundance sequences:")
    print(f"  >= 10 reads: {high_abundance_10:,} sequences")
    print(f"  >= 100 reads: {high_abundance_100:,} sequences")
    print(f"  >= 1000 reads: {high_abundance_1000:,} sequences")
    print(f"")
    print(f"Top 10 most abundant sequences:")
    sorted_seqs = sorted(seq_counts.items(), key=lambda x: x[1], reverse=True)
    for i, (seq, count) in enumerate(sorted_seqs[:10], 1):
        rpm = (count / total_reads) * 1000000 if total_reads > 0 else 0
        display_seq = seq[:50] + ('...' if len(seq) > 50 else '')
        print(f"  {i:2d}. {display_seq} (reads: {count}, RPM: {rpm:.2f})")


def main():
    """
    Command-line interface for sequence counting and ranking.

    Parses arguments, processes input file, and generates ranked output.
    """
    ap = argparse.ArgumentParser(
        description="Count sequence abundances and generate ranked FASTA file"
    )
    ap.add_argument("input", help="Input FASTQ or FASTA file (can be gzipped)")
    ap.add_argument("output", help="Output FASTA file with ranked sequences")
    ap.add_argument("--min-length", type=int, default=20,
                    help="Minimum sequence length to include (default: 20)")
    ap.add_argument("--input-format", choices=['fastq', 'fasta', 'auto'], default='auto',
                    help="Input file format (default: auto-detect)")
    ap.add_argument("--quiet", action="store_true",
                    help="Suppress summary statistics output")

    args = ap.parse_args()

    # Validate input file exists
    if not os.path.exists(args.input):
        print(f"Error: Input file not found: {args.input}")
        return 1

    # Create output directory if needed
    output_dir = os.path.dirname(args.output)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    try:
        # Determine input format
        if args.input_format == 'auto':
            input_format = detect_file_format(args.input)
            print(f"Auto-detected input format: {input_format}")
        else:
            input_format = args.input_format

        # Read and count sequences based on format
        if input_format == 'fastq':
            seq_counts = read_fastq_sequences(args.input, args.min_length)
        elif input_format == 'fasta':
            seq_counts = read_fasta_sequences(args.input, args.min_length)
        else:
            print(f"Error: Unsupported input format: {input_format}")
            return 1

        if not seq_counts:
            print("Error: No sequences found in input file")
            return 1

        # Calculate total reads (sum of all abundances)
        total_reads = sum(seq_counts.values())

        # Write ranked FASTA file
        write_fastaptamer_fasta(seq_counts, args.output, total_reads)

        # Print summary unless quiet mode
        if not args.quiet:
            print_summary(seq_counts, total_reads, args.min_length)

        print(f"\nSequence counting completed successfully!")
        return 0

    except Exception as e:
        print(f"Error processing file: {e}")
        import traceback
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    sys.exit(main())
