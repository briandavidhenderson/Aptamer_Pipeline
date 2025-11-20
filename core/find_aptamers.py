#!/usr/bin/env python3
"""
find_aptamers.py - Amplicon Extractor Module

This module extracts primer-flanked DNA/RNA amplicons from next-generation sequencing (NGS) data.

ALGORITHM OVERVIEW:
    This tool performs primer-based sequence extraction with the following workflow:

    1. Primer Matching: For each sequence, searches for both forward (F) and reverse
       primer patterns. The reverse primer is always searched for as its reverse-complement
       (revcomp(R)) to ensure we're matching the actual primer binding sites.

    2. Bidirectional Search: Each sequence is tested in both orientations:
       - Forward orientation (as-is)
       - Reverse complement orientation (if forward not found)
       This handles sequencing runs that may come from either strand.

    3. Sequence Extraction: Once both primers are located, the full amplicon
       (including primers) is extracted. The variable region between primers
       is filtered by length.

    4. Mismatch Tolerance: Primer matching allows up to k mismatches (default: 1),
       accommodating sequencing errors and primer variants.

INPUT REQUIREMENTS:
    - FASTA or FASTQ files (can be gzip compressed)
    - Forward primer sequence (5'->3')
    - Reverse primer sequence (5'->3')

OUTPUT:
    - FASTA or FASTQ file with extracted amplicons
    - All sequences in forward orientation
    - Full amplicon sequences (including both primers)

USAGE EXAMPLES:
    # Basic extraction with default parameters
    python find_aptamers.py \\
        --input raw_reads.fastq \\
        --out amplicons.fasta \\
        --fwd-primer GCACCTATGGTGCGCTCCGT \\
        --rev-primer AGGCTCCGTCAGTGAGAC

    # Multiple input files with custom length filtering
    python find_aptamers.py \\
        --input file1.fastq --input file2.fastq \\
        --out amplicons.fasta \\
        --fwd-primer GCACCTATGGTGCGCTCCGT \\
        --rev-primer AGGCTCCGTCAGTGAGAC \\
        --min-len 50 --max-len 400 \\
        --max-mm 2

    # With output directory
    python find_aptamers.py \\
        --input raw_reads.fastq \\
        --out amplicons.fasta \\
        --output-dir ./results \\
        --fwd-primer GCACCTATGGTGCGCTCCGT \\
        --rev-primer AGGCTCCGTCAGTGAGAC

NOTES:
    - Supports gzip-compressed files (.gz extension)
    - Variable region length refers to bases between primers only
    - Output is always in forward orientation for consistency
    - Reverse-complemented sequences are annotated with ' extracted_rc' in header
"""

import argparse
import gzip
import sys
import os
from typing import Iterator, Tuple, Optional, List, TextIO

# DNA complement mapping: A<->T, C<->G, N<->N
DNA_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    """
    Calculate reverse complement of DNA sequence.

    Args:
        seq: DNA sequence string

    Returns:
        Reverse complement of the sequence

    Example:
        >>> revcomp("ATCG")
        'CGAT'
    """
    # Using translation table is much faster than character-by-character operations
    return seq.translate(DNA_COMP)[::-1]


def open_maybe_gzip(path: str):
    """
    Open a file, automatically detecting and handling gzip compression.

    Args:
        path: File path (can end with .gz)

    Returns:
        File object (text mode)
    """
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def fastq_reader(path: str) -> Iterator[Tuple[str, str, str, str]]:
    """
    Read FASTQ file and yield sequence records.

    FASTQ Format (4 lines per record):
        - Line 1: @header
        - Line 2: sequence
        - Line 3: + (separator)
        - Line 4: quality scores

    Args:
        path: Path to FASTQ file

    Yields:
        Tuple of (header, sequence, plus_line, quality_scores)
    """
    with open_maybe_gzip(path) as fh:
        while True:
            # Read 4-line FASTQ record
            h = fh.readline()
            if not h:
                break
            s = fh.readline()
            p = fh.readline()
            q = fh.readline()
            if not q:
                break
            yield h.rstrip("\n"), s.rstrip("\n"), p.rstrip("\n"), q.rstrip("\n")


def fasta_reader(path: str) -> Iterator[Tuple[str, str, str, str]]:
    """
    Read FASTA file and yield sequence records.

    FASTA Format:
        - Lines starting with '>': headers
        - Subsequent lines: sequence (can be multi-line)

    Args:
        path: Path to FASTA file

    Yields:
        Tuple of (header, sequence, plus_line, quality_scores)
        Note: For FASTA files, plus_line is '+' and quality_scores is empty string
    """
    with open_maybe_gzip(path) as fh:
        header = None
        seq_lines = []

        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                # Yield previous sequence if we have one
                if header is not None:
                    seq = "".join(seq_lines)
                    yield header, seq, "+", ""
                # Start new sequence
                header = line
                seq_lines = []
            else:
                # Accumulate sequence (FASTA can span multiple lines)
                seq_lines.append(line)

        # Don't forget the last sequence
        if header is not None:
            seq = "".join(seq_lines)
            yield header, seq, "+", ""


def detect_format(path: str) -> str:
    """
    Auto-detect file format (FASTA or FASTQ).

    Uses file extension as primary indicator, falls back to reading first line.

    Args:
        path: File path

    Returns:
        'fasta' or 'fastq'
    """
    lower_path = path.lower()
    # Remove .gz extension for format detection
    if lower_path.endswith('.gz'):
        lower_path = lower_path[:-3]

    # Check extension first (fastest)
    if lower_path.endswith(('.fasta', '.fa', '.fna')):
        return 'fasta'
    elif lower_path.endswith(('.fastq', '.fq')):
        return 'fastq'
    else:
        # Fall back to checking first line
        try:
            with open_maybe_gzip(path) as fh:
                first_line = fh.readline()
                if first_line.startswith('>'):
                    return 'fasta'
                elif first_line.startswith('@'):
                    return 'fastq'
        except:
            pass

    # Default to FASTQ if can't determine
    return 'fastq'


def get_reader(path: str) -> Iterator[Tuple[str, str, str, str]]:
    """
    Get appropriate reader function based on file format.

    Args:
        path: File path

    Returns:
        Iterator of sequence records
    """
    fmt = detect_format(path)
    if fmt == 'fasta':
        return fasta_reader(path)
    else:
        return fastq_reader(path)


def hamming_distance(a: str, b: str) -> int:
    """
    Calculate Hamming distance between two sequences.

    Hamming distance = number of positions where characters differ.
    Assumes sequences are same length.

    Args:
        a: First sequence
        b: Second sequence (must be same length as a)

    Returns:
        Number of mismatches

    Example:
        >>> hamming_distance("ATCG", "ATGG")
        1  # C != G at position 2
    """
    return sum(c1 != c2 for c1, c2 in zip(a, b))


def find_approx(seq: str, motif: str, max_mm: int, start: int = 0, end: Optional[int] = None) -> Optional[int]:
    """
    Find approximate match of motif in sequence.

    Searches for the first occurrence of motif in seq[start:end] allowing
    up to max_mm mismatches. Uses a sliding window approach.

    Algorithm:
        1. Create sliding window of motif length
        2. Calculate Hamming distance at each position
        3. Return position of first window where distance <= max_mm
        4. Return None if no match found

    Args:
        seq: Sequence to search in
        motif: Pattern to search for
        max_mm: Maximum allowed mismatches
        start: Start position in sequence (default: 0)
        end: End position in sequence (default: end of seq)

    Returns:
        Start position of match, or None if not found

    Example:
        >>> find_approx("ATCGATCG", "ATCG", 1)
        0  # Exact match at position 0
        >>> find_approx("ATTGATCG", "ATCG", 1)
        0  # Mismatch at position 2 (T->T) but within tolerance
    """
    m = len(motif)
    if end is None or end > len(seq):
        end = len(seq)

    # Calculate the rightmost position we can start checking
    limit = end - m
    if limit < start:
        return None

    # Scan left-to-right through sequence
    for i in range(start, limit + 1):
        # Extract window and calculate mismatches
        window = seq[i:i+m]
        if hamming_distance(window, motif) <= max_mm:
            return i

    return None


def extract_amplicon_from_strand(
    seq: str,
    qual: str,
    fwd_primer: str,
    rev_primer_rc: str,
    max_mm: int,
    min_len: int,
    max_len: int
) -> Optional[Tuple[str, str]]:
    """
    Extract amplicon from a single DNA strand orientation.

    Process:
        1. Find forward primer in sequence
        2. Find reverse primer (as RC) downstream of forward
        3. Validate variable region length (between primers)
        4. Return full amplicon including both primers

    Args:
        seq: DNA sequence to search
        qual: Quality scores (FASTQ only, empty string for FASTA)
        fwd_primer: Forward primer sequence
        rev_primer_rc: Reverse complement of reverse primer
        max_mm: Maximum mismatches allowed in primer matching
        min_len: Minimum length of variable region (between primers)
        max_len: Maximum length of variable region

    Returns:
        Tuple of (amplicon_sequence, amplicon_quality) if found, None otherwise

    Note:
        Returns the full amplicon INCLUDING primer sequences.
        Variable region length is measured between primer end and reverse primer start.
    """
    # Find forward primer in sequence
    f_idx = find_approx(seq, fwd_primer, max_mm)
    if f_idx is None:
        return None

    # Start amplicon at beginning of forward primer (INCLUDE it)
    amp_start = f_idx

    # Search for reverse-complement downstream of forward primer
    # The search starts where forward primer ends
    search_start = f_idx + len(fwd_primer)
    r_idx = find_approx(seq, rev_primer_rc, max_mm, start=search_start)
    if r_idx is None:
        return None

    # End amplicon at end of reverse primer (INCLUDE it)
    amp_end = r_idx + len(rev_primer_rc)

    # Sanity check
    if amp_end <= amp_start:
        return None

    # Calculate variable region length (between primers, not including them)
    # This is used for length filtering
    variable_region_len = r_idx - (f_idx + len(fwd_primer))

    # Apply length filters to variable region only
    if variable_region_len < min_len or variable_region_len > max_len:
        return None

    # Extract amplicon with both primers
    amp_seq = seq[amp_start:amp_end]
    amp_qual = qual[amp_start:amp_end]

    return amp_seq, amp_qual


def process_stream(
    reader: Iterator[Tuple[str, str, str, str]],
    fwd_primer: str,
    rev_primer: str,
    max_mm: int,
    min_len: int,
    max_len: int,
    out_fh: TextIO,
    output_format: str = 'fasta'
) -> Tuple[int, int]:
    """
    Process reads from file stream, extracting amplicons.

    For each read:
        1. Try to extract amplicon from forward strand
        2. If not found, try reverse-complement strand
        3. Write successful amplicons to output file

    Args:
        reader: Iterator of sequence records
        fwd_primer: Forward primer sequence
        rev_primer: Reverse primer sequence
        max_mm: Maximum mismatches in primer matching
        min_len: Minimum variable region length
        max_len: Maximum variable region length
        out_fh: Output file handle
        output_format: 'fasta' or 'fastq'

    Returns:
        Tuple of (amplicons_written, total_reads_processed)
    """
    written = 0
    total_reads = 0
    rev_primer_rc = revcomp(rev_primer)

    for header, seq, plus, qual in reader:
        total_reads += 1

        # Try forward orientation first
        hit = extract_amplicon_from_strand(seq, qual, fwd_primer, rev_primer_rc, max_mm, min_len, max_len)
        if hit is not None:
            amp_seq, amp_qual = hit
            if output_format == 'fastq' and qual:
                out_fh.write(f"{header}\n{amp_seq}\n{plus}\n{amp_qual}\n")
            else:
                # FASTA output
                hdr = header if header.startswith('>') else '>' + header.lstrip('@')
                out_fh.write(f"{hdr}\n{amp_seq}\n")
            written += 1
            continue

        # Try reverse-complement orientation if forward failed
        seq_rc = revcomp(seq)
        qual_rc = qual[::-1] if qual else ""  # Reverse qualities to stay aligned
        hit = extract_amplicon_from_strand(seq_rc, qual_rc, fwd_primer, rev_primer_rc, max_mm, min_len, max_len)
        if hit is not None:
            amp_seq, amp_qual = hit
            # Annotate header to indicate reverse-complement origin
            hdr = header if header.endswith("\n") else header
            if " extracted_rc" not in hdr:
                hdr = hdr.rstrip("\n") + " extracted_rc"

            if output_format == 'fastq' and qual:
                out_fh.write(f"{hdr}\n{amp_seq}\n{plus}\n{amp_qual}\n")
            else:
                # FASTA output
                hdr = hdr if hdr.startswith('>') else '>' + hdr.lstrip('@')
                out_fh.write(f"{hdr}\n{amp_seq}\n")
            written += 1

    return written, total_reads


def main():
    """
    Command-line interface for amplicon extraction.

    Parses arguments, processes input files, and reports statistics.
    """
    ap = argparse.ArgumentParser(
        description="Extract primer-defined amplicons from FASTA/FASTQ files.",
        epilog="Example: python find_aptamers.py --input file1.fastq --input file2.fasta "
               "--out amplicons.fasta --fwd-primer ATCG --rev-primer CGTA --max-mm 1"
    )
    ap.add_argument("--input", "-i", action='append', dest='inputs',
                    help="Input FASTA/FASTQ file(s). Can be specified multiple times. Supports .gz compression.")
    ap.add_argument("--out", "-o", help="Output file with extracted amplicons (FASTA or FASTQ)")
    ap.add_argument("--output-dir", "--output-folder", dest='output_dir',
                    help="Output directory (optional). If specified, output file will be created here.")
    ap.add_argument("--fwd-primer", "--forward-primer", required=True,
                    help="Forward primer sequence (5'->3')")
    ap.add_argument("--rev-primer", "--reverse-primer", required=True,
                    help="Reverse primer sequence (5'->3')")
    ap.add_argument("--max-mm", type=int, default=1,
                    help="Max mismatches allowed in primer matches (default: 1)")
    ap.add_argument("--min-len", type=int, default=30,
                    help="Minimum variable region length (default: 30)")
    ap.add_argument("--max-len", type=int, default=300,
                    help="Maximum variable region length (default: 300)")
    ap.add_argument("--format", choices=['fasta', 'fastq', 'auto'], default='auto',
                    help="Output format: fasta, fastq, or auto (default: auto, based on output filename)")

    # Legacy support for old argument names
    ap.add_argument("--forward", help=argparse.SUPPRESS)
    ap.add_argument("--reverse", help=argparse.SUPPRESS)

    args = ap.parse_args()

    # Handle legacy arguments
    input_files = []
    if args.inputs:
        input_files.extend(args.inputs)
    if args.forward:
        input_files.append(args.forward)
    if args.reverse:
        input_files.append(args.reverse)

    # Validate inputs
    if not input_files:
        print("ERROR: No input files specified. Use --input to specify one or more input files.", file=sys.stderr)
        sys.exit(1)

    if not args.out:
        print("ERROR: Output file must be specified with --out", file=sys.stderr)
        sys.exit(1)

    # Determine output path
    output_path = args.out
    if args.output_dir:
        os.makedirs(args.output_dir, exist_ok=True)
        output_path = os.path.join(args.output_dir, os.path.basename(args.out))

    # Determine output format
    output_format = args.format
    if output_format == 'auto':
        output_format = detect_format(output_path)

    # Open output file
    try:
        out_fh = open(output_path, "w")
    except Exception as e:
        print(f"ERROR: cannot open output {output_path}: {e}", file=sys.stderr)
        sys.exit(1)

    # Process all input files
    total_written = 0
    total_reads = 0
    total_files = len(input_files)

    print(f"Processing {total_files} input file(s)...")
    print(f"Forward primer: {args.fwd_primer}")
    print(f"Reverse primer: {args.rev_primer}")
    print(f"Max mismatches: {args.max_mm}")
    print(f"Variable region length: {args.min_len}-{args.max_len} bp")
    print()

    try:
        for idx, input_file in enumerate(input_files, 1):
            if not os.path.exists(input_file):
                print(f"WARNING: File not found: {input_file}, skipping...", file=sys.stderr)
                continue

            file_format = detect_format(input_file)
            print(f"[{idx}/{total_files}] Processing {input_file} ({file_format})...")

            try:
                reader = get_reader(input_file)
                count, file_reads = process_stream(
                    reader,
                    args.fwd_primer,
                    args.rev_primer,
                    args.max_mm,
                    args.min_len,
                    args.max_len,
                    out_fh,
                    output_format
                )
                success_rate = (count / file_reads * 100) if file_reads > 0 else 0
                print(f"  -> Found {count:,} amplicons in {file_reads:,} reads ({success_rate:.2f}% success rate)")
                total_written += count
                total_reads += file_reads
            except Exception as e:
                print(f"ERROR processing {input_file}: {e}", file=sys.stderr)
                continue
    finally:
        out_fh.close()

    print()
    success_rate = (total_written / total_reads * 100) if total_reads > 0 else 0
    print(f"Done! Found {total_written:,} aptamer sequences in {total_reads:,} total reads ({success_rate:.2f}% success rate)")
    print(f"Wrote {total_written:,} amplicons to {output_path}")
    print(f"All sequences are in forward orientation.")


if __name__ == "__main__":
    main()
