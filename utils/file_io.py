"""
File I/O utility functions for the aptamer pipeline.

This module handles file operations commonly needed in the pipeline.
"""

import gzip
import os
from typing import Iterator, Tuple, TextIO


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


def open_text(filepath: str):
    """
    Open a text file, automatically handling gzip compression.

    Args:
        filepath: Path to file (can end with .gz)

    Returns:
        File object in text mode
    """
    if filepath.endswith('.gz') or is_gzipped(filepath):
        return gzip.open(filepath, 'rt', encoding='utf-8')
    else:
        return open(filepath, 'r', encoding='utf-8')


def ensure_directory(filepath: str) -> None:
    """
    Ensure directory exists for a file path.

    Creates parent directories if they don't exist.

    Args:
        filepath: File path
    """
    directory = os.path.dirname(filepath)
    if directory and not os.path.exists(directory):
        os.makedirs(directory, exist_ok=True)


def read_fasta(filepath: str) -> Iterator[Tuple[str, str]]:
    """
    Read FASTA file and yield (header, sequence) tuples.

    Handles multi-line sequences and gzip compression.

    Args:
        filepath: Path to FASTA file

    Yields:
        Tuple of (header, sequence)
    """
    with open_text(filepath) as f:
        header = None
        seq_lines = []

        for line in f:
            line = line.rstrip('\n')
            if line.startswith('>'):
                # Yield previous sequence if exists
                if header is not None:
                    seq = ''.join(seq_lines)
                    yield header, seq
                header = line
                seq_lines = []
            else:
                seq_lines.append(line)

        # Yield last sequence
        if header is not None:
            seq = ''.join(seq_lines)
            yield header, seq


def read_fastq(filepath: str) -> Iterator[Tuple[str, str, str, str]]:
    """
    Read FASTQ file and yield (header, sequence, plus, quality) tuples.

    Handles gzip compression.

    Args:
        filepath: Path to FASTQ file

    Yields:
        Tuple of (header, sequence, plus_line, quality_scores)
    """
    with open_text(filepath) as f:
        while True:
            header = f.readline().rstrip('\n')
            if not header:
                break

            sequence = f.readline().rstrip('\n')
            plus = f.readline().rstrip('\n')
            quality = f.readline().rstrip('\n')

            if not quality:
                break

            yield header, sequence, plus, quality


def write_fasta(filepath: str, sequences: list) -> None:
    """
    Write sequences to FASTA file.

    Args:
        filepath: Output file path
        sequences: List of (header, sequence) tuples or (header, sequence, None)
    """
    ensure_directory(filepath)

    with open(filepath, 'w') as f:
        for item in sequences:
            if len(item) == 2:
                header, seq = item
                f.write(f"{header}\n{seq}\n")
            elif len(item) == 3:
                header, seq, _ = item
                f.write(f"{header}\n{seq}\n")


def write_fastq(filepath: str, records: list) -> None:
    """
    Write sequences to FASTQ file.

    Args:
        filepath: Output file path
        records: List of (header, sequence, plus, quality) tuples
    """
    ensure_directory(filepath)

    with open(filepath, 'w') as f:
        for header, seq, plus, qual in records:
            f.write(f"{header}\n{seq}\n{plus}\n{qual}\n")


def count_sequences(filepath: str) -> int:
    """
    Count number of sequences in FASTA/FASTQ file.

    Efficient method that doesn't load entire file.

    Args:
        filepath: Path to sequence file

    Returns:
        Number of sequences
    """
    count = 0
    with open_text(filepath) as f:
        for line in f:
            if line.startswith('>') or line.startswith('@'):
                count += 1

    # For FASTQ, divide by 4 since each record is 4 lines
    if filepath.endswith('.fastq') or filepath.endswith('.fq') or filepath.endswith('.fastq.gz'):
        count = count // 4

    return count


def get_file_size(filepath: str) -> str:
    """
    Get human-readable file size.

    Args:
        filepath: Path to file

    Returns:
        File size as string (e.g., "1.2 MB")
    """
    size_bytes = os.path.getsize(filepath)

    for unit in ['B', 'KB', 'MB', 'GB', 'TB']:
        if size_bytes < 1024.0:
            return f"{size_bytes:.1f} {unit}"
        size_bytes /= 1024.0

    return f"{size_bytes:.1f} PB"


def detect_format(filepath: str) -> str:
    """
    Detect file format (FASTA or FASTQ).

    Args:
        filepath: Path to file

    Returns:
        'fasta', 'fastq', or 'unknown'
    """
    # Check extension first
    lower_path = filepath.lower()
    if lower_path.endswith('.gz'):
        lower_path = lower_path[:-3]

    if lower_path.endswith(('.fasta', '.fa', '.fna')):
        return 'fasta'
    elif lower_path.endswith(('.fastq', '.fq')):
        return 'fastq'

    # Check first line
    try:
        with open_text(filepath) as f:
            first_line = f.readline()
            if first_line.startswith('>'):
                return 'fasta'
            elif first_line.startswith('@'):
                return 'fastq'
    except:
        pass

    return 'unknown'


def validate_fasta(filepath: str) -> Tuple[bool, str]:
    """
    Validate FASTA file format.

    Args:
        filepath: Path to FASTA file

    Returns:
        Tuple of (is_valid, error_message)
    """
    try:
        has_header = False
        has_sequence = False
        line_num = 0

        with open_text(filepath) as f:
            for line_num, line in enumerate(f, 1):
                line = line.rstrip('\n')

                if not line:
                    continue

                if line.startswith('>'):
                    if not has_header and not has_sequence:
                        has_header = True
                    elif has_sequence:
                        has_header = True
                        has_sequence = False
                    else:
                        return False, f"Line {line_num}: Empty sequence before new header"
                else:
                    if has_header:
                        has_sequence = True
                    else:
                        return False, f"Line {line_num}: Sequence without header"

                    # Check for invalid characters
                    if not all(c in 'ATCGNatcgn-' for c in line):
                        invalid = [c for c in line if c not in 'ATCGNatcgn-']
                        return False, f"Line {line_num}: Invalid characters: {set(invalid)}"

        if not has_header:
            return False, "No FASTA headers found"

        return True, ""

    except Exception as e:
        return False, str(e)


def validate_fastq(filepath: str) -> Tuple[bool, str]:
    """
    Validate FASTQ file format.

    Args:
        filepath: Path to FASTQ file

    Returns:
        Tuple of (is_valid, error_message)
    """
    try:
        line_num = 0
        records = 0

        with open_text(filepath) as f:
            lines = []
            for line in f:
                lines.append(line.rstrip('\n'))
                line_num += 1

                # Process in groups of 4
                if len(lines) == 4:
                    header, seq, plus, qual = lines

                    # Validate format
                    if not header.startswith('@'):
                        return False, f"Line {line_num - 3}: Header must start with @"

                    if not plus.startswith('+'):
                        return False, f"Line {line_num - 1}: Separator must start with +"

                    if len(seq) != len(qual):
                        return False, f"Line {line_num}: Sequence and quality lengths don't match"

                    records += 1
                    lines = []

        if len(lines) > 0:
            return False, f"Incomplete record at end of file ({len(lines)} lines)"

        return True, ""

    except Exception as e:
        return False, str(e)


if __name__ == "__main__":
    print("File I/O utilities loaded. Import and use as needed.")
