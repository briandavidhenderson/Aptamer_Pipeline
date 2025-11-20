# Core Pipeline Module

This module contains the three essential steps of aptamer library processing:

1. **find_aptamers.py** - Primer-based sequence extraction
2. **count_aptamers.py** - Abundance counting and ranking
3. **cluster_aptamers.py** - Edit distance-based clustering

## Step 1: Amplicon Extraction (`find_aptamers.py`)

Extracts primer-flanked sequences from NGS reads.

### Algorithm

For each sequence in the input file:
1. Try forward orientation:
   - Find forward primer (5'→3') allowing up to k mismatches
   - Find reverse primer (as reverse-complement) downstream
   - If both found and variable region length passes filters, extract full amplicon
2. If forward orientation fails, try reverse-complement orientation
3. Output successful amplicons in forward orientation

### Usage

```bash
python find_aptamers.py \
    --input raw_reads.fastq \
    --out amplicons.fasta \
    --fwd-primer GCACCTATGGTGCGCTCCGT \
    --rev-primer AGGCTCCGTCAGTGAGAC \
    --max-mm 1 \
    --min-len 30 \
    --max-len 300
```

### Parameters

- `--input` / `-i`: Input FASTQ/FASTA file(s) [required, can specify multiple times]
- `--out` / `-o`: Output FASTA file [required]
- `--fwd-primer`: Forward primer sequence 5'→3' [required]
- `--rev-primer`: Reverse primer sequence 5'→3' [required]
- `--max-mm`: Maximum mismatches in primer matching [default: 1]
- `--min-len`: Minimum variable region length in bp [default: 30]
- `--max-len`: Maximum variable region length in bp [default: 300]
- `--output-dir`: Directory for output files [optional]
- `--format`: Output format: fasta, fastq, or auto [default: auto]

### Input/Output

**Input:**
- FASTA or FASTQ files (supports .gz compression)
- Multiple files can be specified with multiple `--input` arguments

**Output:**
```
>original_header or >original_header extracted_rc
TCGATCGATCGATCGATCG
```

### Performance

- **Typical speed:** 100k-1M reads per minute (depending on sequence length)
- **Memory:** Minimal (streaming processing)
- **Supports:** gzip-compressed input files

### Key Algorithms

#### Hamming Distance
```python
def hamming_distance(seq1, seq2):
    """Number of positions where sequences differ"""
    return sum(c1 != c2 for c1, c2 in zip(seq1, seq2))
```

#### Approximate Matching
```python
def find_approx(seq, motif, max_mm):
    """Find first occurrence of motif allowing up to max_mm mismatches"""
    for i in range(len(seq) - len(motif) + 1):
        if hamming_distance(seq[i:i+len(motif)], motif) <= max_mm:
            return i
    return None
```

---

## Step 2: Abundance Counting (`count_aptamers.py`)

Counts unique sequences and generates RPM-normalized ranking.

### Algorithm

1. Read all sequences from input file
2. Normalize sequences (uppercase, U→T)
3. Count occurrences of each unique sequence (using Python Counter)
4. Sort by abundance (descending)
5. Calculate RPM normalization
6. Output in FASTAptamer format

### Usage

```bash
python count_aptamers.py \
    amplicons.fasta \
    counted.fasta \
    --min-length 20
```

### Parameters

- `input`: Input FASTQ/FASTA file [required, positional]
- `output`: Output FASTA file [required, positional]
- `--min-length`: Minimum sequence length [default: 20]
- `--input-format`: Explicitly specify input format: fastq, fasta, auto [default: auto]
- `--quiet`: Suppress summary statistics

### Input/Output

**Input:**
- FASTA or FASTQ files
- For FASTA files, can include synthetic data with `abundance=N` in header

**Output:**
```
>RANK-1-READS-10000-RPM-50000.00
ATCGATCGATCGATCGATCGATCGATCGATCGATCG
>RANK-2-READS-5000-RPM-25000.00
ATCGATCGATCGATCGATCGATCGATCGATCGATCG
```

### Header Format Explanation

- **RANK**: Sequence ranking by abundance (1 = most abundant)
- **READS**: Total number of reads for this sequence
- **RPM**: Reads per million = (reads / total_reads) × 1,000,000

### Performance

- **Typical speed:** <30 seconds for 1M reads
- **Memory:** O(unique_sequences)
- **Scalability:** Tested with 500k+ unique sequences

### Key Functions

#### RPM Calculation
```python
def calculate_rpm(seq_counts, total_reads):
    """Normalize counts to reads per million"""
    rpm = {}
    for seq, count in seq_counts.items():
        rpm[seq] = (count / total_reads) * 1_000_000
    return rpm
```

#### Abundance Parsing
```python
def parse_abundance_from_header(header):
    """Extract abundance from synthetic data header"""
    match = re.search(r'abundance=(\d+)', header)
    return int(match.group(1)) if match else 1
```

---

## Step 3: Sequence Clustering (`cluster_aptamers.py`)

Groups similar sequences based on edit distance.

### Algorithm

**Greedy Clustering:**
1. Filter sequences by minimum read count
2. Sort by abundance (high→low) to ensure abundant sequences become representatives
3. For each sequence:
   - Compare edit distance to existing cluster representatives
   - If distance ≤ threshold, add to nearest cluster
   - Otherwise, create new cluster
4. Stop when reaching max_clusters limit

### Complexity

- **Time:** O(n × m × L) where n=sequences, m=clusters, L=sequence_length
- **Space:** O(n)
- Optimized with early termination in edit distance calculation

### Usage

```bash
python cluster_aptamers.py \
    counted.fasta \
    clustered.fasta \
    --distance 2 \
    --filter 10 \
    --max-clusters 10000
```

### Parameters

- `input`: Input FASTA file from count_aptamers [required, positional]
- `output`: Output FASTA file with clusters [required, positional]
- `--distance`: Maximum edit distance for clustering [default: 2]
- `--filter`: Minimum reads per sequence before clustering [default: 0]
- `--max-clusters`: Maximum number of clusters to create [default: unlimited]
- `--quiet`: Suppress summary statistics

### Input/Output

**Input:**
```
>RANK-1-READS-1000-RPM-5000.00
ATCGATCGATCGATCGATCGATCGATCGATCGATCG
```

**Output:**
```
>CLUSTER-1-SIZE-5-READS-4500-RPM-22500.00
ATCGATCGATCGATCGATCGATCGATCGATCGATCG
>CLUSTER-1-RANK-1-READS-1000-RPM-5000.00
ATCGATCGATCGATCGATCGATCGATCGATCGATCG
>CLUSTER-1-RANK-2-READS-900-RPM-4500.00
ATCGATCGATCGATCGATCGATCGATCGATCGATCG
```

### Edit Distance

Hamming distance for equal-length sequences (most common in aptamer data):

```python
def edit_distance(seq1, seq2, max_distance=None):
    """Calculate edit distance with early termination"""
    distance = 0
    for i in range(len(seq1)):
        if seq1[i] != seq2[i]:
            distance += 1
            if max_distance is not None and distance > max_distance:
                return distance  # Early exit
    return distance
```

### Clustering Strategy

The greedy approach works well because:
1. **Fast:** O(n×m) comparisons instead of O(n²)
2. **Deterministic:** Same input = same output
3. **Effective:** Abundant sequences become good representatives
4. **Practical:** Captures biological sequence families well

### Performance Tuning

| Strategy | Effect |
|----------|--------|
| Increase `--distance` | Fewer, larger clusters |
| Decrease `--distance` | More, smaller clusters |
| Use `--filter N` | Faster clustering, fewer small clusters |
| Reduce with `--max-clusters` | Stops early, saves time |

---

## Workflow Example

Complete 3-step workflow:

```bash
#!/bin/bash

# Step 1: Extract amplicons
echo "Step 1: Extracting amplicons..."
python find_aptamers.py \
    --input raw_reads.fastq \
    --out amplicons.fasta \
    --fwd-primer GCACCTATGGTGCGCTCCGT \
    --rev-primer AGGCTCCGTCAGTGAGAC \
    --max-mm 1

# Step 2: Count and rank
echo "Step 2: Counting sequences..."
python count_aptamers.py \
    amplicons.fasta \
    counted.fasta \
    --min-length 30

# Step 3: Cluster
echo "Step 3: Clustering sequences..."
python cluster_aptamers.py \
    counted.fasta \
    clustered.fasta \
    --distance 2 \
    --filter 10

echo "Done! Results in clustered.fasta"
```

## Common Parameters & Recommendations

### For Relaxed Extraction (more sequences)
```bash
python find_aptamers.py \
    --input raw.fastq \
    --out amplicons.fasta \
    --max-mm 2 \           # More tolerant of errors
    --min-len 40 \         # Shorter minimum
    --max-len 500          # Longer maximum
```

### For Strict Extraction (high quality)
```bash
python find_aptamers.py \
    --input raw.fastq \
    --out amplicons.fasta \
    --max-mm 0 \           # Exact matches only
    --min-len 60 \         # Longer minimum
    --max-len 300          # Shorter maximum
```

### For Large Datasets (speed priority)
```bash
python cluster_aptamers.py \
    counted.fasta \
    clustered.fasta \
    --distance 3 \         # Looser clustering
    --filter 100 \         # Remove noise
    --max-clusters 5000    # Limit output
```

### For Detailed Analysis (accuracy priority)
```bash
python cluster_aptamers.py \
    counted.fasta \
    clustered.fasta \
    --distance 1 \         # Strict clustering
    --filter 0             # Keep all sequences
```

---

## Error Handling

Common errors and solutions:

| Error | Cause | Solution |
|-------|-------|----------|
| "File not found" | Input file doesn't exist | Check file path |
| "No sequences found" | Empty input or format error | Verify input format |
| "Primer not found" | Wrong primer sequences | Verify sequences match data |
| "Memory error" | Dataset too large | Use `--filter` to reduce |

---

## Testing

```bash
# Test find_aptamers
python -m pytest test_find_aptamers.py -v

# Test count_aptamers
python -m pytest test_count_aptamers.py -v

# Test cluster_aptamers
python -m pytest test_cluster_aptamers.py -v

# Run all tests
python -m pytest -v
```

---

## See Also

- [Main README](../README.md) - Pipeline overview
- [Structure Module](../structure/README.md) - Structure prediction and analysis
