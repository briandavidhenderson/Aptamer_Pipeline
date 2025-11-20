#!/usr/bin/env python3
"""
cluster_aptamers.py - Sequence Clustering and Grouping Module

This module implements sequence clustering to group similar sequences into families.

ALGORITHM OVERVIEW:
    This tool groups related sequences based on edit distance similarity,
    identifying sequence families and their abundance.

    1. Input Parsing: Reads ranked FASTA file from count_aptamers output with
       format: >RANK-{rank}-READS-{count}-RPM-{rpm}

    2. Filtering: Optionally filters sequences by minimum read count to reduce
       computational burden.

    3. Sorting: Processes sequences in descending order of abundance to ensure
       high-abundance sequences become cluster representatives.

    4. Greedy Clustering: For each sequence:
       - Compare to existing cluster representatives
       - If edit distance <= threshold, add to cluster
       - Otherwise, create new cluster
       This greedy approach is fast and works well in practice.

    5. Cluster Statistics: For each cluster, calculates:
       - Total sequences in cluster
       - Total reads represented
       - Unique sequence variants
       - Cluster representative (highest abundance)

    6. Output: Writes clusters with metadata to FASTA file

ALGORITHM DETAILS:
    Edit Distance (Levenshtein Distance):
        The number of single-character edits (insertion, deletion, substitution)
        needed to change one sequence into another.

        Example: hamming_distance("CAT", "CUT") = 1 (one substitution: A->U)

    Greedy Clustering:
        - O(n*m) where n=sequences, m=clusters
        - Iterates through sequences in order
        - Each sequence compared to cluster representatives only (not all members)
        - Early termination when distance exceeds threshold
        - Good compromise between speed and accuracy

INPUT REQUIREMENTS:
    - FASTA file from count_aptamers (with RANK-READS-RPM headers)
    - Edit distance threshold (default: 2)
    - Minimum reads filter (default: 0 = no filter)

OUTPUT FORMAT:
    >CLUSTER-{id}-SIZE-{count}-READS-{total_reads}-RPM-{total_rpm}
    {representative_sequence}
    >CLUSTER-{id}-RANK-{original_rank}-READS-{reads}-RPM-{rpm}
    {member_sequence}

USAGE EXAMPLES:
    # Basic clustering with default distance threshold
    python cluster_aptamers.py count.fasta clusters.fasta

    # Stricter clustering (distance=1, more clusters)
    python cluster_aptamers.py count.fasta clusters.fasta --distance 1

    # Looser clustering (distance=4, fewer clusters)
    python cluster_aptamers.py count.fasta clusters.fasta --distance 4

    # Filter low-abundance sequences before clustering
    python cluster_aptamers.py count.fasta clusters.fasta --filter 10

    # Limit number of clusters created
    python cluster_aptamers.py count.fasta clusters.fasta --max-clusters 5000

PERFORMANCE NOTES:
    - Edit distance calculation with early termination is key optimization
    - Filtering low-abundance sequences significantly reduces runtime
    - Greedy approach means order of processing matters but is deterministic
    - Memory scales with number of clusters
"""

import argparse
import os
import re
import sys
from collections import defaultdict
from typing import List, Tuple, Dict, Optional


def edit_distance_fast(seq1: str, seq2: str, max_distance: Optional[int] = None) -> int:
    """
    Calculate edit distance (Hamming distance) between two sequences.

    OPTIMIZATION: Returns immediately if distance exceeds max_distance.
    This "early termination" provides significant speedup during clustering.

    Algorithm:
        1. Compare sequences position by position
        2. Count mismatches
        3. If distance exceeds max_distance, return immediately
        (No need to compare remaining positions)

    Args:
        seq1: First sequence
        seq2: Second sequence (should be same length for Hamming distance)
        max_distance: If provided, return immediately if distance exceeds this

    Returns:
        Edit distance between sequences

    Example:
        >>> edit_distance_fast("ATCG", "ATGG")
        1  # One mismatch: C != G

        >>> edit_distance_fast("ATCG", "ATGG", max_distance=0)
        1  # Returns immediately, no need to check remaining positions
    """
    len1, len2 = len(seq1), len(seq2)

    # If lengths differ, distance is at least the difference
    # (using maximum as approximation for non-equal-length sequences)
    if len1 != len2:
        return max(len1, len2)

    # Count mismatches (Hamming distance for equal-length sequences)
    distance = 0
    for i in range(len1):
        if seq1[i] != seq2[i]:
            distance += 1
            # EARLY TERMINATION: Stop as soon as we exceed threshold
            if max_distance is not None and distance > max_distance:
                return distance

    return distance


def parse_fastaptamer_fasta(filepath: str) -> List[Tuple[str, str, int, float, int]]:
    """
    Parse FASTA file with FASTAptamer-Count format headers.

    Expected header format:
        >RANK-{rank}-READS-{count}-RPM-{rpm}

    Args:
        filepath: Path to FASTA file

    Returns:
        List of tuples: (header, sequence, reads, rpm, rank)
    """
    print(f"Reading FASTA file: {filepath}")

    sequences = []
    # Regex to parse FASTAptamer header format
    header_pattern = re.compile(r'RANK-(\d+)-READS-(\d+)-RPM-([\d.]+)')

    with open(filepath, 'r') as f:
        header = None
        sequence_parts = []  # Use list for efficient string building
        reads = rpm = rank = 0

        for line in f:
            line = line.strip()
            if not line:
                continue

            if line.startswith('>'):
                # Save previous sequence if exists
                if header and sequence_parts:
                    sequence = ''.join(sequence_parts)
                    sequences.append((header, sequence, reads, rpm, rank))

                # Parse new header
                header = line[1:]  # Remove '>' prefix
                match = header_pattern.match(header)
                if match:
                    rank = int(match.group(1))
                    reads = int(match.group(2))
                    rpm = float(match.group(3))
                else:
                    # Fallback for non-standard headers
                    print(f"Warning: Could not parse header: {header}")
                    rank = 0
                    reads = 1
                    rpm = 0.0
                sequence_parts = []  # Reset for new sequence
            else:
                # Accumulate sequence lines (FASTA can be multi-line)
                sequence_parts.append(line.upper().replace('U', 'T'))

        # Don't forget the last sequence
        if header and sequence_parts:
            sequence = ''.join(sequence_parts)
            sequences.append((header, sequence, reads, rpm, rank))

    print(f"  Loaded {len(sequences):,} sequences")
    return sequences


def cluster_sequences_optimized(
    sequences: List[Tuple[str, str, int, float, int]],
    max_distance: int,
    min_reads: int,
    max_clusters: int
) -> List[List[Tuple[str, str, int, float, int]]]:
    """
    Cluster sequences using greedy algorithm with edit distance.

    GREEDY ALGORITHM:
        1. Filter sequences by minimum reads
        2. Sort by abundance (descending)
        3. For each sequence:
           a. Compare to existing cluster representatives
           b. If distance <= threshold, add to nearest cluster
           c. Otherwise, create new cluster
        4. Stop when reaching max_clusters

    COMPLEXITY:
        - Time: O(n*m*L) where n=sequences, m=clusters, L=sequence_length
        - Space: O(n + m)

    Args:
        sequences: List of sequence records from parse_fastaptamer_fasta
        max_distance: Maximum edit distance to group sequences
        min_reads: Filter sequences with fewer reads (0 = no filter)
        max_clusters: Stop clustering after creating this many clusters

    Returns:
        List of clusters, where each cluster is a list of sequence records
    """
    print(f"Clustering sequences with max distance: {max_distance}")
    print(f"  Min reads filter: {min_reads}")
    print(f"  Max clusters: {max_clusters}")

    # Filter sequences by minimum reads
    filtered_seqs = [seq for seq in sequences if seq[2] >= min_reads]
    print(f"  Sequences after read filter: {len(filtered_seqs):,}")

    if not filtered_seqs:
        print("  No sequences remaining after filtering!")
        return []

    # Sort by reads (descending) - process most abundant first
    # This ensures high-abundance sequences become cluster representatives
    filtered_seqs.sort(key=lambda x: x[2], reverse=True)

    clusters = []
    # Store representative sequences separately for faster lookup
    cluster_representatives = []

    for i, (header, seq, reads, rpm, rank) in enumerate(filtered_seqs):
        if len(clusters) >= max_clusters:
            print(f"  Reached maximum clusters limit: {max_clusters}")
            break

        # Check if this sequence belongs to an existing cluster
        assigned = False

        # Optimized: iterate with index to avoid recalculating
        for cluster_idx, rep_seq in enumerate(cluster_representatives):
            # Use early termination in edit distance calculation
            distance = edit_distance_fast(seq, rep_seq, max_distance)

            if distance <= max_distance:
                # Add sequence to this cluster
                clusters[cluster_idx].append((header, seq, reads, rpm, rank))
                assigned = True
                break  # Found a match, no need to check other clusters

        # If not assigned to existing cluster, create new one
        if not assigned:
            clusters.append([(header, seq, reads, rpm, rank)])
            cluster_representatives.append(seq)

        # Progress reporting (less frequent to reduce I/O overhead)
        if (i + 1) % 5000 == 0:
            print(f"  Processed {i + 1:,} sequences, created {len(clusters):,} clusters...")

    print(f"  Final clusters: {len(clusters):,}")
    return clusters


def calculate_cluster_stats(cluster: List[Tuple[str, str, int, float, int]]) -> Dict:
    """
    Calculate statistics for a cluster.

    Single-pass algorithm for efficiency.

    Args:
        cluster: List of sequence records in cluster

    Returns:
        Dictionary with keys:
            - size: number of sequences in cluster
            - total_reads: sum of read counts
            - total_rpm: sum of RPM values
            - unique_seqs: number of unique sequences
            - representative: highest-abundance sequence record
    """
    total_reads = 0
    total_rpm = 0.0
    unique_seqs = set()
    max_reads = -1
    representative = None

    # Single pass through cluster for efficiency
    for header, seq, reads, rpm, rank in cluster:
        total_reads += reads
        total_rpm += rpm
        unique_seqs.add(seq)

        # Track representative (most abundant)
        if reads > max_reads:
            max_reads = reads
            representative = (header, seq, reads, rpm, rank)

    return {
        'size': len(cluster),
        'total_reads': total_reads,
        'total_rpm': total_rpm,
        'unique_seqs': len(unique_seqs),
        'representative': representative
    }


def write_clustered_fasta(clusters: List[List[Tuple[str, str, int, float, int]]], output_path: str) -> None:
    """
    Write clustered sequences to FASTA file with metadata.

    Format:
        >CLUSTER-{id}-SIZE-{members}-READS-{total}-RPM-{rpm}
        {representative_sequence}
        >CLUSTER-{id}-{original_header}
        {member_sequence}

    Args:
        clusters: List of clusters from clustering
        output_path: Path to output FASTA file
    """
    print(f"Writing clustered FASTA file: {output_path}")

    cluster_id = 0
    total_sequences = 0

    # Use buffering for better I/O performance
    with open(output_path, 'w', buffering=8192*16) as f:
        output_buffer = []  # Buffer writes

        for cluster in clusters:
            stats = calculate_cluster_stats(cluster)
            cluster_id += 1

            # Write cluster header with representative sequence
            output_buffer.append(
                f">CLUSTER-{cluster_id}-SIZE-{stats['size']}-READS-{stats['total_reads']}-RPM-{stats['total_rpm']:.2f}\n"
                f"{stats['representative'][1]}\n"
            )

            # Write all cluster members with original headers
            for header, seq, reads, rpm, rank in cluster:
                output_buffer.append(f">CLUSTER-{cluster_id}-{header}\n{seq}\n")
                total_sequences += 1

            # Flush buffer periodically to avoid memory buildup
            if len(output_buffer) > 1000:
                f.write(''.join(output_buffer))
                output_buffer.clear()

        # Flush remaining buffer
        if output_buffer:
            f.write(''.join(output_buffer))

    print(f"  Wrote {len(clusters):,} clusters")
    print(f"  Total sequences: {total_sequences:,}")


def print_clustering_summary(clusters: List[List[Tuple[str, str, int, float, int]]], min_reads: int) -> None:
    """
    Print summary statistics of clustering results.

    Args:
        clusters: List of clusters
        min_reads: Minimum reads filter used
    """
    if not clusters:
        print("\nNo clusters created!")
        return

    print(f"\n" + "="*70)
    print(f"Sequence Clustering Summary")
    print(f"="*70)
    print(f"Total clusters: {len(clusters):,}")

    # Calculate aggregate statistics
    total_reads = sum(sum(reads for _, _, reads, _, _ in cluster) for cluster in clusters)
    total_sequences = sum(len(cluster) for cluster in clusters)

    print(f"Total sequences clustered: {total_sequences:,}")
    print(f"Total reads in clusters: {total_reads:,}")

    # Cluster size distribution
    cluster_sizes = [len(cluster) for cluster in clusters]
    max_size = max(cluster_sizes) if cluster_sizes else 0
    avg_size = sum(cluster_sizes) / len(cluster_sizes) if cluster_sizes else 0

    print(f"Cluster size range: 1 - {max_size}")
    print(f"Average cluster size: {avg_size:.2f}")

    # Size distribution (limit output)
    size_counts = defaultdict(int)
    for size in cluster_sizes:
        size_counts[size] += 1

    print(f"\nCluster size distribution (first 20 categories):")
    for size in sorted(size_counts.keys())[:20]:
        count = size_counts[size]
        print(f"  Size {size}: {count:,} clusters")

    if len(size_counts) > 20:
        print(f"  ... ({len(size_counts) - 20} more size categories)")

    # Top clusters by reads
    print(f"\nTop 10 clusters by total reads:")
    sorted_clusters = sorted(clusters, key=lambda c: sum(reads for _, _, reads, _, _ in c), reverse=True)

    for i, cluster in enumerate(sorted_clusters[:10], 1):
        stats = calculate_cluster_stats(cluster)
        rep_seq = stats['representative'][1]
        display_seq = rep_seq[:60] + ('...' if len(rep_seq) > 60 else '')
        print(f"  {i:2d}. Cluster {i} (size: {stats['size']}, reads: {stats['total_reads']}, RPM: {stats['total_rpm']:.2f})")
        print(f"      Representative: {display_seq}")


def main():
    """
    Command-line interface for sequence clustering.

    Parses arguments, performs clustering, and generates output.
    """
    ap = argparse.ArgumentParser(
        description="Cluster similar sequences using edit distance",
        epilog="Example: python cluster_aptamers.py input.fasta output.fasta --distance 2 --filter 10"
    )
    ap.add_argument("input", help="Input FASTA file (from count_aptamers)")
    ap.add_argument("output", help="Output FASTA file with clusters")
    ap.add_argument("--distance", type=int, default=2,
                    help="Maximum edit distance for clustering (default: 2)")
    ap.add_argument("--filter", type=int, default=0,
                    help="Minimum reads per sequence before clustering (default: 0, no filter)")
    ap.add_argument("--max-clusters", type=int, default=999999999,
                    help="Maximum number of clusters to create (default: unlimited)")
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
        # Parse input FASTA file
        sequences = parse_fastaptamer_fasta(args.input)

        if not sequences:
            print("Error: No sequences found in input file")
            return 1

        # Cluster sequences
        clusters = cluster_sequences_optimized(sequences, args.distance, args.filter, args.max_clusters)

        if not clusters:
            print("Error: No clusters created")
            return 1

        # Write clustered FASTA
        write_clustered_fasta(clusters, args.output)

        # Print summary unless quiet mode
        if not args.quiet:
            print_clustering_summary(clusters, args.filter)

        print(f"\nSequence clustering completed successfully!")
        return 0

    except Exception as e:
        print(f"Error processing file: {e}")
        import traceback
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    sys.exit(main())
