# Structure Prediction and Analysis Module

This module performs RNA/DNA secondary structure prediction and comprehensive structural analysis.

- **fold_full_dataset.py** - Structure prediction using thermodynamic algorithms
- **analyze_rna_structure_withrules.py** - Structural element analysis and visualization

## Step 4: Structure Prediction (`fold_full_dataset.py`)

Predicts secondary structures using free energy minimization.

### Algorithm

Uses thermodynamic models to predict the most stable secondary structure:

1. **ViennaRNA (Primary):**
   - Uses RNA.fold() with DNA parameters (Mathews 2004)
   - Predicts minimum free energy structure
   - Fastest and most accurate

2. **RNAfold (Fallback):**
   - Command-line tool from ViennaRNA package
   - Used if Python bindings unavailable

3. **Simple Folding (Fallback):**
   - Basic Watson-Crick base pairing
   - Used if neither ViennaRNA nor RNAfold available

### Output Format

4-line FASTA format:
```
>sequence_id
ATCGATCGATCGATCGATCGATCGATCGATCGATCG
..((...))...((((...))))...
Energy: -25.45 kcal/mol
```

**Line Breakdown:**
- Line 1: Header (sequence identifier)
- Line 2: DNA/RNA sequence
- Line 3: Dot-bracket notation
  - `(` = base pairs opening
  - `)` = base pairs closing
  - `.` = unpaired bases
- Line 4: Energy value in kcal/mol

### Dot-Bracket Notation

Represents secondary structure as paired bases:

```
Sequence: GCGATACGATCG
Structure: (.((..).).).
           ││ ││  │ │ │
           └─┘└──┘ └─┘
```

### Usage

```bash
python fold_full_dataset.py \
    input.fasta \
    --output output_folded.fasta \
    --dna \
    --temp 37
```

### Parameters

- `input`: Input FASTA file [required, positional]
- `--output`: Output FASTA file [default: input_folded.fasta]
- `--dna`: Use DNA parameters (default)
- `--rna`: Use RNA parameters
- `--temp`: Folding temperature in °C [default: 37.0]
- `--simple`: Use simple folding method (for testing)

### DNA vs RNA Parameters

**DNA Parameters (Mathews 2004):**
- Used for DNA aptamers
- Incorporates DNA-specific thermodynamic values
- More accurate for DNA sequences

**RNA Parameters (Standard):**
- Used for RNA sequences
- Default ViennaRNA parameters
- Can also be used for RNA aptamers

### Temperature Effects

Structure predictions are temperature-dependent:

```bash
# Room temperature (25°C)
python fold_full_dataset.py input.fasta --output folded_25.fasta --temp 25

# Body temperature (37°C)
python fold_full_dataset.py input.fasta --output folded_37.fasta --temp 37

# High temperature (50°C)
python fold_full_dataset.py input.fasta --output folded_50.fasta --temp 50
```

### Performance

| Dataset Size | Time (with ViennaRNA) | Notes |
|--------------|----------------------|-------|
| 1,000 seqs | <1 second | Fast |
| 10,000 seqs | ~10 seconds | Reasonable |
| 100,000 seqs | ~2-3 minutes | Patient required |

**Speed Tips:**
- ViennaRNA is much faster than RNAfold
- Smaller sequences fold faster
- Pre-filter low-quality sequences

### Installation

#### ViennaRNA (Recommended)

```bash
# Via conda (easiest)
conda install -c bioconda viennarna

# Via package manager (Linux)
sudo apt-get install viennarna  # Ubuntu/Debian
brew install viennarna          # macOS

# From source
# https://www.tbi.univie.ac.at/RNA/
```

#### RNAfold (Fallback)

Usually installed with ViennaRNA package.

### Troubleshooting

**"ViennaRNA not found"**
```bash
conda install -c bioconda viennarna
```

**"RNAfold command not found"**
```bash
# Make sure ViennaRNA is installed
which RNAfold
# Add to PATH if needed
export PATH="$PATH:/path/to/viennarna/bin"
```

**"Module 'RNA' not found"**
```bash
# Reinstall ViennaRNA with Python bindings
conda install -c bioconda viennarna
# Or explicitly install Python package
pip install viennarna
```

---

## Step 5: Structure Analysis (`analyze_rna_structure_withrules.py`)

Comprehensive analysis of structural properties.

### Features

1. **Structural Element Analysis:**
   - Hairpin loops (terminal and internal)
   - Junctions (where multiple stems meet)
   - Bulges (unpaired bases in helices)
   - Internal loops
   - Multiloops

2. **Heterogeneity Metrics:**
   - Position-by-position sequence variability
   - Sequence logos
   - Entropy calculations

3. **Distribution Analysis:**
   - Hairpin size distributions
   - Energy distributions
   - Structural complexity metrics

4. **Visualizations:**
   - Junction structure examples
   - Hairpin examples
   - Sequence heterogeneity heatmaps
   - Distribution plots
   - 2D structure representations

### Usage

```bash
python analyze_rna_structure_withrules.py \
    folded.fasta \
    --output-dir results/ \
    --sampling top \
    --max-seqs 10000
```

### Parameters

- `input`: Input FASTA file with structures [required, positional]
- `--output-dir`: Directory for output files [default: ./analysis_results]
- `--max-seqs`: Maximum sequences to analyze [default: all]
- `--sampling`: Sampling method: random or top [default: top]
- `--seed`: Random seed for reproducibility [default: 42]

### Input Format

Requires 4-line FASTA format from fold_full_dataset:
```
>header
SEQUENCE
..((...))...
Energy: -25.45 kcal/mol
```

### Output Files

Analysis generates multiple visualization and data files:

```
results/
├── element_sequences.txt           # Extracted structural elements
├── summary_statistics.txt          # Overview statistics
│
├── visualizations/
│   ├── hairpin_distribution.png    # Size distribution of hairpins
│   ├── energy_histogram.png        # Folding energy distribution
│   ├── energy_vs_hairpins.png      # 2D scatter plot
│   ├── junction_types.png          # Junction classification
│   ├── hairpin_examples.png        # 2D structure examples
│   ├── junction_examples.png       # Junction structure examples
│   ├── heterogeneity_heatmap.png   # Position variability
│   ├── sequence_logo.png           # Consensus patterns
│   └── complexity_metrics.png      # Structural complexity
│
└── data/
    ├── hairpin_list.csv            # Hairpin coordinates
    ├── junction_list.csv           # Junction coordinates
    └── element_stats.json           # Detailed statistics
```

### Key Analyses

#### 1. Hairpin Detection

Identifies stem-loop structures:
```
    G-C
   G   C
  G     C
A-U     U-A
T-A     A-T
   GC-CG
```

#### 2. Junction Analysis

Analyzes where multiple stems connect:
- 3-way junctions (3 stems)
- 4-way junctions (4 stems)
- Complex junctions (>4 stems)

#### 3. Heterogeneity Calculation

Measures sequence variation at each position:

```
Position 1: A:45%, T:30%, G:20%, C:5%  → High heterogeneity
Position 2: A:98%, T:2%, G:0%, C:0%     → Low heterogeneity
```

#### 4. Energy Distribution

Analyzes folding stability:
- More negative = more stable
- Distribution indicates sequence diversity

### Sampling Options

For large datasets, use sampling to speed up analysis:

```bash
# Analyze top 1000 most abundant sequences
python analyze_rna_structure_withrules.py \
    folded.fasta \
    --sampling top \
    --max-seqs 1000

# Analyze random 5000 sequences
python analyze_rna_structure_withrules.py \
    folded.fasta \
    --sampling random \
    --max-seqs 5000 \
    --seed 12345
```

### Dependencies

Required packages:
- `forgi` - RNA structure analysis
- `matplotlib` - Plotting
- `seaborn` - Statistical visualization
- `numpy` - Numerical operations
- `tqdm` - Progress bars

Install:
```bash
pip install forgi matplotlib seaborn numpy tqdm
```

### Performance

| Dataset Size | Sampling | Time | Output Size |
|--------------|----------|------|-------------|
| 1,000 seqs | None | ~5 sec | ~1 MB |
| 10,000 seqs | Top 5k | ~15 sec | ~2 MB |
| 100,000 seqs | Random 10k | ~30 sec | ~2 MB |

### Interpretation

**Energy Histogram:**
- Left peak = stable structures (negative energy)
- Right peak = unstable structures
- Bimodal = sequence diversity

**Hairpin Distribution:**
- Large hairpins = long terminal loops
- Small hairpins = compact structures
- Peak position indicates selection for certain stability

**Heterogeneity Heatmap:**
- Red = high variability (good for design diversity)
- Blue = conserved (important for function)

**Sequence Logo:**
- Tall letters = conserved positions
- Short letters = variable positions

---

## Complete Workflow

From clustering to analysis:

```bash
#!/bin/bash

# Input: clustered.fasta from core pipeline

echo "Step 4: Predicting structures..."
python fold_full_dataset.py \
    clustered.fasta \
    --output folded.fasta \
    --dna \
    --temp 37

echo "Step 5: Analyzing structures..."
python analyze_rna_structure_withrules.py \
    folded.fasta \
    --output-dir analysis_results/ \
    --sampling top \
    --max-seqs 10000

echo "Analysis complete! Results in analysis_results/"
ls -lah analysis_results/
```

---

## Advanced Usage

### Custom Temperature Analysis

Compare structures at different temperatures:

```bash
for temp in 25 30 37 42; do
    echo "Folding at ${temp}°C..."
    python fold_full_dataset.py \
        input.fasta \
        --output "folded_${temp}.fasta" \
        --temp "$temp"
done
```

### Batch Processing

Process multiple sequence files:

```bash
for fasta in *.fasta; do
    echo "Processing $fasta..."
    python fold_full_dataset.py "$fasta" \
        --output "${fasta%.fasta}_folded.fasta"

    python analyze_rna_structure_withrules.py \
        "${fasta%.fasta}_folded.fasta" \
        --output-dir "analysis_${fasta%.fasta}/"
done
```

### High-Throughput Analysis

For very large datasets:

```bash
# Step 1: Filter to top sequences only
head -4000 folded.fasta > folded_top1000.fasta

# Step 2: Analyze
python analyze_rna_structure_withrules.py \
    folded_top1000.fasta \
    --output-dir results/
```

---

## Troubleshooting

| Issue | Solution |
|-------|----------|
| "forgi not installed" | `pip install forgi` |
| "No structures to analyze" | Check input format (must be 4-line FASTA) |
| "Matplotlib backend error" | Already handled (uses Agg backend) |
| "Memory error on large files" | Use `--sampling` to reduce input size |
| "All sequences filtered out" | Check sequence quality and length |

---

## See Also

- [Main README](../README.md) - Pipeline overview
- [Core Module](../core/README.md) - Sequence extraction and clustering
- [forgi Documentation](http://viennarna.github.io/forgi/) - Structure library
- [ViennaRNA Documentation](https://www.tbi.univie.ac.at/RNA/) - Folding algorithms
