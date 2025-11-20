# Aptamer Pipeline: DNA Sequence Analysis and Structure Prediction

A comprehensive Python pipeline for analyzing and predicting secondary structures of DNA aptamer libraries from next-generation sequencing (NGS) data.

This pipeline implements a production-ready workflow for SELEX (Systematic Evolution of Ligands by EXponential Enrichment) and aptamer library analysis, featuring:

- **Primer-based sequence extraction** with mismatch tolerance
- **Abundance counting and normalization** (RPM: reads per million)
- **Edit distance-based clustering** to identify sequence families
- **Secondary structure prediction** using ViennaRNA
- **Comprehensive structural analysis** and visualization

## Quick Start

### Installation

```bash
# Clone or download the repository
cd aptamer_pipeline

# Install Python dependencies
pip install -r requirements.txt

# Optional: Install ViennaRNA for DNA structure prediction
# See "Dependencies" section below
```

### Basic Usage

```bash
# Extract amplicons from raw reads
python core/find_aptamers.py \
    --input raw_reads.fastq \
    --out amplicons.fasta \
    --fwd-primer GCACCTATGGTGCGCTCCGT \
    --rev-primer AGGCTCCGTCAGTGAGAC

# Count sequence abundances and rank
python core/count_aptamers.py \
    amplicons.fasta \
    counted.fasta

# Cluster similar sequences
python core/cluster_aptamers.py \
    counted.fasta \
    clustered.fasta \
    --distance 2 \
    --filter 10

# Fold sequences to predict structures
python structure/fold_full_dataset.py \
    clustered.fasta \
    --output folded.fasta

# Analyze structural properties
python structure/analyze_rna_structure_withrules.py \
    folded.fasta \
    --output-dir analysis_results/
```

### Configuration-Based Pipeline

Use the unified configuration file for reproducible, documented runs:

```bash
# Edit config.yaml with your parameters
nano config.yaml

# Run pipeline with configuration
python core/find_aptamers.py \
    --input raw_reads.fastq \
    --out amplicons.fasta \
    --config config.yaml
```

## Pipeline Overview

### Step 1: Amplicon Extraction (`find_aptamers.py`)

Extracts primer-flanked sequences from raw NGS reads.

**What it does:**
- Searches for forward and reverse primers in both DNA strands
- Allows configurable mismatch tolerance
- Filters by variable region length
- Outputs sequences in forward orientation

**Input:** FASTQ or FASTA files (can be gzip-compressed)
**Output:** FASTA file with extracted amplicons

**Key Parameters:**
- `--fwd-primer`: Forward primer sequence (5'→3')
- `--rev-primer`: Reverse primer sequence (5'→3')
- `--max-mm`: Maximum mismatches allowed (default: 1)
- `--min-len`: Minimum variable region length (default: 30 bp)
- `--max-len`: Maximum variable region length (default: 300 bp)

**Example:**
```bash
python core/find_aptamers.py \
    --input raw_reads.fastq \
    --out amplicons.fasta \
    --fwd-primer GCACCTATGGTGCGCTCCGT \
    --rev-primer AGGCTCCGTCAGTGAGAC \
    --max-mm 1 \
    --min-len 50 \
    --max-len 400
```

### Step 2: Abundance Counting (`count_aptamers.py`)

Counts unique sequences and generates RPM-normalized ranking.

**What it does:**
- Counts occurrences of each unique sequence
- Normalizes to reads per million (RPM)
- Ranks sequences by abundance
- Generates FASTAptamer-format FASTA output

**Input:** FASTA or FASTQ files (output from find_aptamers)
**Output:** Ranked FASTA with format: `>RANK-{n}-READS-{count}-RPM-{rpm}`

**Key Parameters:**
- `--min-length`: Minimum sequence length (default: 20 bp)
- `--input-format`: Explicitly specify fasta or fastq
- `--quiet`: Suppress summary statistics

**Example:**
```bash
python core/count_aptamers.py \
    amplicons.fasta \
    counted.fasta \
    --min-length 30
```

### Step 3: Sequence Clustering (`cluster_aptamers.py`)

Groups similar sequences using edit distance-based clustering.

**What it does:**
- Groups sequences within edit distance threshold
- Uses greedy clustering algorithm (fast, accurate)
- Generates cluster statistics
- Identifies cluster representatives

**Input:** Ranked FASTA from count_aptamers
**Output:** FASTA with clustered sequences organized by family

**Key Parameters:**
- `--distance`: Edit distance threshold (default: 2)
- `--filter`: Minimum reads per sequence (default: 0)
- `--max-clusters`: Stop after creating N clusters

**Example:**
```bash
python core/cluster_aptamers.py \
    counted.fasta \
    clustered.fasta \
    --distance 2 \
    --filter 10 \
    --max-clusters 10000
```

### Step 4: Structure Prediction (`fold_full_dataset.py`)

Predicts secondary structures using thermodynamic calculations.

**What it does:**
- Uses ViennaRNA with DNA-specific parameters
- Falls back to RNAfold command-line tool if needed
- Outputs dot-bracket notation
- Includes folding free energy

**Input:** FASTA file with sequences
**Output:** 4-line FASTA format with structures:
```
>header
SEQUENCE
..((...))..
Energy: -25.45 kcal/mol
```

**Key Parameters:**
- `--output`: Output file path
- `--temp`: Folding temperature (default: 37°C)
- `--rna` / `--dna`: Molecule type (default: DNA)

**Example:**
```bash
python structure/fold_full_dataset.py \
    clustered.fasta \
    --output folded.fasta \
    --dna \
    --temp 37
```

### Step 5: Structure Analysis (`analyze_rna_structure_withrules.py`)

Comprehensive analysis and visualization of structural properties.

**What it does:**
- Analyzes junction types and distributions
- Identifies structural elements (hairpins, bulges, helices)
- Generates heterogeneity metrics
- Creates publication-quality visualizations

**Input:** Folded FASTA from fold_full_dataset
**Output:** PNG/PDF visualizations and data files

**Key Parameters:**
- `--output-dir`: Output directory for results
- `--max-seqs`: Limit number of sequences to analyze
- `--sampling`: Use random or top sequences

**Example:**
```bash
python structure/analyze_rna_structure_withrules.py \
    folded.fasta \
    --output-dir analysis_results/ \
    --sampling top \
    --max-seqs 1000
```

## Directory Structure

```
aptamer_pipeline/
├── README.md                          # This file
├── requirements.txt                   # Python dependencies
├── config.yaml                        # Configuration file
│
├── core/                              # Core analysis modules
│   ├── README.md                      # Core module documentation
│   ├── __init__.py
│   ├── find_aptamers.py              # Primer-based extraction
│   ├── count_aptamers.py             # Abundance counting
│   └── cluster_aptamers.py           # Sequence clustering
│
├── structure/                         # Structure analysis
│   ├── README.md                      # Structure module documentation
│   ├── __init__.py
│   ├── fold_full_dataset.py          # Structure prediction
│   └── analyze_rna_structure_withrules.py  # Structural analysis
│
├── utils/                             # Shared utilities
│   ├── __init__.py
│   ├── sequence_utils.py             # Sequence operations
│   └── file_io.py                    # File I/O utilities
│
├── examples/                          # Usage examples
│   ├── basic_pipeline_example.sh     # Complete bash pipeline
│   ├── standalone_analysis_example.py # Python library usage
│   └── example_data/                 # Small test datasets
│
└── tests/                             # Unit tests
    ├── __init__.py
    ├── test_find_aptamers.py
    ├── test_count_aptamers.py
    └── test_cluster_aptamers.py
```

## Results Folder Organization

Results are organized in a standard structure with naming convention:
`{ProjectName}_{SelectionType}_{RoundNumber}`

Example: `Protein_1_Selex_Round_3`

```
results/
└── Protein_1_Selex_Round_3/
    ├── README.md                    # Run-specific documentation
    ├── round_1/
    │   ├── reads_found.fasta       # Extracted amplicons
    │   ├── count.fasta             # Counted sequences
    │   ├── cluster.fasta           # Clustered sequences
    │   └── analysis/
    │       ├── structures/         # Folded sequences
    │       ├── visualizations/     # Analysis plots
    │       └── summary_report.txt  # Statistics
    ├── round_2/
    └── round_3/
```

## Configuration

The `config.yaml` file controls all pipeline parameters:

### Key Sections

**Primers:** Forward/reverse primer sequences and mismatch tolerance
**Sequence Filtering:** Length constraints and quality thresholds
**Clustering:** Edit distance threshold and filtering options
**Folding:** Temperature and DNA parameter settings
**Structure Analysis:** Analysis types and visualization options
**Output:** Directory structure and file naming conventions

See `config.yaml` for detailed documentation of all parameters.

## Dependencies

### Required

- Python 3.7+
- NumPy
- Biopython

### Recommended

- **ViennaRNA** (for fast, accurate structure prediction)
  ```bash
  # Install via conda (recommended)
  conda install -c bioconda viennarna

  # Or install from source
  # https://www.tbi.univie.ac.at/RNA/
  ```

- **forgi** (for structural analysis)
  ```bash
  pip install forgi
  ```

- **matplotlib, seaborn** (for visualizations)
  ```bash
  pip install matplotlib seaborn
  ```

### Optional

- **UNAfold** (alternative to ViennaRNA)
  ```bash
  conda install -c bioconda unafold
  ```

Install all dependencies:
```bash
pip install -r requirements.txt
conda install -c bioconda viennarna forgi
```

## Usage Patterns

### As a Bash Pipeline

Combine all steps in a shell script:

```bash
#!/bin/bash
INPUT="raw_reads.fastq"
PROJECT="MyProject"
ROUND=1

python core/find_aptamers.py \
    --input "$INPUT" \
    --out "results/${PROJECT}_Round${ROUND}/reads_found.fasta" \
    --config config.yaml

python core/count_aptamers.py \
    "results/${PROJECT}_Round${ROUND}/reads_found.fasta" \
    "results/${PROJECT}_Round${ROUND}/count.fasta"

python core/cluster_aptamers.py \
    "results/${PROJECT}_Round${ROUND}/count.fasta" \
    "results/${PROJECT}_Round${ROUND}/cluster.fasta" \
    --distance 2

python structure/fold_full_dataset.py \
    "results/${PROJECT}_Round${ROUND}/cluster.fasta" \
    --output "results/${PROJECT}_Round${ROUND}/folded.fasta"
```

See `examples/basic_pipeline_example.sh` for complete example.

### As a Python Library

Use the modules directly in Python scripts:

```python
from aptamer_pipeline.core import find_aptamers, count_aptamers
from aptamer_pipeline.structure import fold_full_dataset

# Extract amplicons
find_aptamers.main([
    '--input', 'raw_reads.fastq',
    '--out', 'amplicons.fasta',
    '--fwd-primer', 'GCACCTATGGTGCGCTCCGT',
    '--rev-primer', 'AGGCTCCGTCAGTGAGAC'
])

# Count and rank
seq_counts = count_aptamers.read_fastq_sequences('amplicons.fasta')
```

See `examples/standalone_analysis_example.py` for more details.

## Performance

Performance scales well for large NGS datasets:

- **1 million reads:** ~5-10 seconds (extraction + counting)
- **100k unique sequences:** ~2-5 seconds (clustering)
- **10k sequences:** ~30 seconds (structure folding, with ViennaRNA)

Performance tips:
- Use `--filter` in clustering to remove low-abundance sequences
- Enable parallel processing where available
- Use gzipped input files for faster I/O

## Testing

Run unit tests:

```bash
python -m pytest tests/
```

Run with specific test file:

```bash
python -m pytest tests/test_find_aptamers.py -v
```

Run example pipeline:

```bash
bash examples/basic_pipeline_example.sh
```

## Troubleshooting

### "ViennaRNA not found"

Install ViennaRNA Python bindings:
```bash
conda install -c bioconda viennarna
```

### "forgi package not installed"

Install forgi:
```bash
pip install forgi
```

### Memory issues with large datasets

Use `--filter` parameter to remove low-abundance sequences:
```bash
python core/cluster_aptamers.py input.fasta output.fasta --filter 100
```

### Slow performance

- Use gzip-compressed input files
- Enable parallel processing (when available)
- Reduce number of sequences with `--sampling` in analysis

## Citation

If you use this pipeline in your research, please cite:

```bibtex
@software{aptamer_pipeline_2024,
  title = {Aptamer Pipeline: DNA Sequence Analysis and Structure Prediction},
  author = {Your Lab Name},
  year = {2024},
  url = {https://github.com/yourlab/aptamer-pipeline}
}
```

## Contributing

Contributions are welcome! Please:

1. Fork the repository
2. Create a feature branch
3. Make your changes with tests
4. Submit a pull request

## License

This project is licensed under the MIT License - see LICENSE file for details.

## Support

For issues, questions, or suggestions:

- Open an issue on GitHub
- Check existing documentation
- See examples folder for usage patterns

## Authors

- Your Name - Pipeline Development

## Acknowledgments

- ViennaRNA team for structure prediction algorithms
- forgi developers for structural analysis tools
- FASTAptamer authors for the original clustering approach

---

**Last Updated:** November 2024
**Version:** 1.0.0
