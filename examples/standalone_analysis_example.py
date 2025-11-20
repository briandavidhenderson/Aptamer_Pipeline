#!/usr/bin/env python3
"""
Standalone Python Example: Using Aptamer Pipeline as a Library

This example demonstrates how to use the aptamer pipeline modules directly
from Python code, without relying on command-line interfaces.

USAGE:
    python3 standalone_analysis_example.py

REQUIREMENTS:
    - Python 3.7+
    - Aptamer pipeline installed and in Python path
"""

import sys
import os
from pathlib import Path

# Add parent directory to path to import aptamer_pipeline
sys.path.insert(0, str(Path(__file__).parent.parent))

# Import pipeline modules
from core import find_aptamers, count_aptamers, cluster_aptamers


def example_1_basic_extraction():
    """
    Example 1: Basic Amplicon Extraction

    Extracts primer-flanked sequences from a FASTQ file using
    the find_aptamers module directly.
    """
    print("\n" + "="*70)
    print("EXAMPLE 1: Basic Amplicon Extraction")
    print("="*70 + "\n")

    # Example parameters
    input_file = "example_data/sample_reads.fastq"
    output_file = "/tmp/example_amplicons.fasta"

    print(f"Input:  {input_file}")
    print(f"Output: {output_file}")
    print()

    # Check if example file exists
    if not os.path.exists(input_file):
        print(f"Note: Example file '{input_file}' not found.")
        print("In real usage, you would provide actual FASTQ data.\n")
        return

    # Method 1: Using command-line interface
    print("Using command-line interface:")
    import argparse
    sys.argv = [
        'find_aptamers.py',
        '--input', input_file,
        '--out', output_file,
        '--fwd-primer', 'GCACCTATGGTGCGCTCCGT',
        '--rev-primer', 'AGGCTCCGTCAGTGAGAC',
        '--max-mm', '1',
        '--min-len', '30',
        '--max-len', '300'
    ]

    try:
        find_aptamers.main()
        print(f"\n✓ Extraction complete. Output: {output_file}\n")
    except SystemExit:
        pass

    # Method 2: Using functions directly
    print("\nUsing functions directly:")

    # Initialize counters
    total_amplicons = 0
    total_reads = 0

    # Process the file
    fwd_primer = 'GCACCTATGGTGCGCTCCGT'
    rev_primer = 'AGGCTCCGTCAGTGAGAC'
    max_mm = 1
    min_len = 30
    max_len = 300

    # Get the reader
    reader = find_aptamers.get_reader(input_file)

    # Create output file
    with open(output_file, 'w') as out_fh:
        count, file_reads = find_aptamers.process_stream(
            reader,
            fwd_primer,
            rev_primer,
            max_mm,
            min_len,
            max_len,
            out_fh,
            'fasta'
        )
        total_amplicons += count
        total_reads += file_reads

    print(f"Amplicons found: {total_amplicons}")
    print(f"Total reads: {total_reads}")
    if total_reads > 0:
        print(f"Success rate: {total_amplicons/total_reads*100:.2f}%\n")


def example_2_sequence_counting():
    """
    Example 2: Sequence Abundance Counting

    Counts unique sequences and generates RPM normalization
    using count_aptamers module.
    """
    print("\n" + "="*70)
    print("EXAMPLE 2: Sequence Abundance Counting")
    print("="*70 + "\n")

    print("This example shows how to count sequence abundances.\n")

    # Example FASTA sequence data
    example_fasta = "/tmp/example_sequences.fasta"
    example_output = "/tmp/example_counted.fasta"

    # Create example FASTA file
    example_seqs = [
        (">seq_1", "ATCGATCGATCGATCG"),
        (">seq_2", "ATCGATCGATCGATCG"),  # Same as seq_1
        (">seq_1", "ATCGATCGATCGATCG"),  # Again seq_1
        (">seq_3", "GCTAGCTAGCTAGCTA"),
    ]

    print(f"Creating example data: {example_fasta}")
    with open(example_fasta, 'w') as f:
        for header, seq in example_seqs:
            f.write(f"{header}\n{seq}\n")

    print(f"Input sequences: {len(example_seqs)}")
    print(f"Unique sequences: 2\n")

    # Method 1: Using dedicated functions
    print("Reading sequences from FASTA file:")

    # Read FASTA directly
    seq_counts = count_aptamers.read_fasta_sequences(example_fasta, min_length=10)

    print(f"Loaded {len(seq_counts)} unique sequences")
    print()

    # Display counts
    print("Sequence abundances:")
    for seq, count in sorted(seq_counts.items(), key=lambda x: x[1], reverse=True):
        print(f"  {seq[:30]}: {count} reads")
    print()

    # Calculate RPM
    total_reads = sum(seq_counts.values())
    print(f"Total reads: {total_reads}")
    rpm_values = count_aptamers.calculate_rpm(seq_counts, total_reads)

    print("RPM normalization:")
    for seq, rpm in sorted(rpm_values.items(), key=lambda x: x[1], reverse=True):
        print(f"  {seq[:30]}: {rpm:.2f} RPM")
    print()

    # Write output
    print(f"Writing ranked sequences to: {example_output}")
    count_aptamers.write_fastaptamer_fasta(seq_counts, example_output, total_reads)
    print("✓ Output complete\n")


def example_3_sequence_clustering():
    """
    Example 3: Sequence Clustering

    Groups similar sequences using edit distance-based clustering.
    """
    print("\n" + "="*70)
    print("EXAMPLE 3: Sequence Clustering")
    print("="*70 + "\n")

    print("This example demonstrates sequence clustering.\n")

    # Create example clustered sequences
    example_fasta = "/tmp/example_for_clustering.fasta"

    # Generate example data with similar sequences
    sequences = [
        (">RANK-1-READS-100-RPM-50000", "ATCGATCGATCGATCG"),
        (">RANK-2-READS-90-RPM-45000", "ATCGATCGATCGATCG"),   # Same (distance 0)
        (">RANK-3-READS-80-RPM-40000", "ATCGTTCGATCGATCG"),   # 1 mismatch
        (">RANK-4-READS-70-RPM-35000", "ATCGTTCGATCGTTCG"),   # 2 mismatches
        (">RANK-5-READS-60-RPM-30000", "GCTAGCTAGCTAGCTA"),   # Different
    ]

    print("Creating example sequences:")
    with open(example_fasta, 'w') as f:
        for header, seq in sequences:
            f.write(f"{header}\n{seq}\n")
            print(f"  {header}: {seq}")
    print()

    # Parse the FASTA file
    print("Parsing sequences...")
    seqs = cluster_aptamers.parse_fastaptamer_fasta(example_fasta)
    print(f"Loaded {len(seqs)} sequences\n")

    # Perform clustering
    print("Clustering with distance threshold = 2:")
    clusters = cluster_aptamers.cluster_sequences_optimized(
        seqs,
        max_distance=2,
        min_reads=0,
        max_clusters=1000
    )

    print(f"Created {len(clusters)} clusters\n")

    # Display cluster details
    print("Cluster details:")
    for cluster_id, cluster in enumerate(clusters, 1):
        stats = cluster_aptamers.calculate_cluster_stats(cluster)
        print(f"\n  Cluster {cluster_id}:")
        print(f"    Size: {stats['size']} members")
        print(f"    Total reads: {stats['total_reads']}")
        print(f"    Representative: {stats['representative'][1]}")

        # Show members
        if stats['size'] <= 5:
            for header, seq, reads, rpm, rank in cluster:
                print(f"      - {header}: {seq} ({reads} reads)")
    print()


def example_4_custom_pipeline():
    """
    Example 4: Custom Pipeline

    Demonstrates creating a custom analysis pipeline by combining
    multiple functions from different modules.
    """
    print("\n" + "="*70)
    print("EXAMPLE 4: Custom Pipeline Analysis")
    print("="*70 + "\n")

    print("""
This example shows how to create a custom analysis pipeline
by combining functions from multiple modules.

A typical custom pipeline might:
1. Extract amplicons with custom parameters
2. Apply multiple filtering steps
3. Count with specialized analysis
4. Cluster with iterative refinement
5. Generate custom reports
    """)

    # Example: Process sequences with custom thresholds
    example_fasta = "/tmp/example_counted.fasta"

    # Create example data
    seqs_to_write = []
    for rank in range(1, 101):
        reads = 10000 // rank
        rpm = (reads / 10000) * 1000000
        seq = "ATCG" * (10 + (rank % 5))
        header = f">RANK-{rank}-READS-{reads}-RPM-{rpm:.2f}"
        seqs_to_write.append((header, seq))

    with open(example_fasta, 'w') as f:
        for header, seq in seqs_to_write:
            f.write(f"{header}\n{seq}\n")

    print(f"Created example dataset with {len(seqs_to_write)} sequences")
    print()

    # Parse sequences
    seqs = cluster_aptamers.parse_fastaptamer_fasta(example_fasta)

    # Custom filtering: Keep sequences above 50 reads
    MIN_READS_THRESHOLD = 50
    filtered_seqs = [seq for seq in seqs if seq[2] >= MIN_READS_THRESHOLD]

    print(f"Total sequences: {len(seqs)}")
    print(f"After filtering (>{MIN_READS_THRESHOLD} reads): {len(filtered_seqs)}")
    print(f"Filtered out: {len(seqs) - len(filtered_seqs)} sequences")
    print()

    # Perform clustering on filtered data
    clusters = cluster_aptamers.cluster_sequences_optimized(
        filtered_seqs,
        max_distance=2,
        min_reads=0,
        max_clusters=1000
    )

    # Custom analysis: Cluster size distribution
    print("Cluster size distribution:")
    cluster_sizes = [len(c) for c in clusters]

    size_histogram = {}
    for size in cluster_sizes:
        size_histogram[size] = size_histogram.get(size, 0) + 1

    for size in sorted(size_histogram.keys())[:10]:
        count = size_histogram[size]
        bar = "█" * min(count, 20)
        print(f"  Size {size:2d}: {bar} ({count} clusters)")

    print()
    print(f"Total clusters: {len(clusters)}")
    print(f"Average cluster size: {sum(cluster_sizes)/len(cluster_sizes):.2f}")
    print(f"Max cluster size: {max(cluster_sizes)}")
    print()


def example_5_direct_function_usage():
    """
    Example 5: Direct Function Usage

    Shows how to use individual utility functions for custom workflows.
    """
    print("\n" + "="*70)
    print("EXAMPLE 5: Direct Function Usage")
    print("="*70 + "\n")

    # Example: Using find_aptamers utilities
    print("Using utility functions from find_aptamers module:")
    print()

    # Reverse complement
    seq = "ATCGATCGATCG"
    rc = find_aptamers.revcomp(seq)
    print(f"  Original: {seq}")
    print(f"  Rev-Comp: {rc}")
    print()

    # Hamming distance
    seq1 = "ATCGATCGATCG"
    seq2 = "ATCGATCGATCA"
    distance = find_aptamers.hamming_distance(seq1, seq2)
    print(f"  Sequence 1: {seq1}")
    print(f"  Sequence 2: {seq2}")
    print(f"  Hamming distance: {distance}")
    print()

    # Approximate matching
    haystack = "GCATCGATCGATCGATCGATCG"
    needle = "ATCGATCG"
    position = find_aptamers.find_approx(haystack, needle, max_mm=1)
    print(f"  Searching for: {needle} (allow 1 mismatch)")
    print(f"  In sequence:   {haystack}")
    print(f"  Found at position: {position}")
    print()


def main():
    """Run all examples."""
    print("""
╔════════════════════════════════════════════════════════════════════╗
║                  APTAMER PIPELINE - USAGE EXAMPLES                 ║
║                                                                    ║
║ This script demonstrates various ways to use the aptamer pipeline ║
║ as a Python library for custom analysis workflows.                ║
╚════════════════════════════════════════════════════════════════════╝
    """)

    try:
        # Run examples
        example_1_basic_extraction()
        example_2_sequence_counting()
        example_3_sequence_clustering()
        example_4_custom_pipeline()
        example_5_direct_function_usage()

        print("\n" + "="*70)
        print("ALL EXAMPLES COMPLETE")
        print("="*70 + "\n")

        print("""
Summary of Examples:

1. Basic Extraction: Using find_aptamers for primer-based extraction
2. Sequence Counting: Abundance counting and RPM normalization
3. Sequence Clustering: Edit distance-based grouping
4. Custom Pipeline: Combining multiple functions for analysis
5. Direct Functions: Using utility functions for custom workflows

Next Steps:

1. Read the module documentation:
   - core/README.md
   - structure/README.md

2. Try the bash pipeline example:
   bash examples/basic_pipeline_example.sh

3. Adapt these examples for your data:
   - Modify parameters as needed
   - Combine functions for custom workflows
   - Add your own analysis steps

For more information, see the main README.md
        """)

    except Exception as e:
        print(f"\n✗ Error: {e}")
        import traceback
        traceback.print_exc()
        return 1

    return 0


if __name__ == "__main__":
    sys.exit(main())
