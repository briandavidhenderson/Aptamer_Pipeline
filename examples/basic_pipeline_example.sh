#!/bin/bash

################################################################################
# Basic Aptamer Pipeline Example
#
# This script demonstrates a complete workflow from raw sequencing reads
# through amplicon extraction, counting, clustering, and structure analysis.
#
# USAGE:
#   bash basic_pipeline_example.sh
#   bash basic_pipeline_example.sh <input_fastq> <output_dir>
#
# REQUIREMENTS:
#   - Python 3.7+
#   - Dependencies from requirements.txt installed
#   - Optional: ViennaRNA for structure prediction
#
# EXPECTED TIME:
#   - 1M reads: ~5-10 minutes for full pipeline
#   - 100k reads: ~1-2 minutes
################################################################################

set -e  # Exit on error

# ============================================================================
# CONFIGURATION
# ============================================================================

# Command-line arguments or defaults
INPUT_FASTQ="${1:-example_data/sample_reads.fastq}"
OUTPUT_DIR="${2:-results/Sample_SELEX_Round_1}"
CONFIG_FILE="../config.yaml"

# Project metadata
PROJECT_NAME="Sample"
SELECTION_TYPE="SELEX"
ROUND_NUMBER="1"

# Pipeline parameters (can override in config.yaml)
FWD_PRIMER="GCACCTATGGTGCGCTCCGT"
REV_PRIMER="AGGCTCCGTCAGTGAGAC"
MAX_MM=1
MIN_LEN=50
MAX_LEN=400

# Output file structure
READS_FOUND="${OUTPUT_DIR}/reads_found.fasta"
COUNTED="${OUTPUT_DIR}/count.fasta"
CLUSTERED="${OUTPUT_DIR}/cluster.fasta"
FOLDED="${OUTPUT_DIR}/folded.fasta"
ANALYSIS_DIR="${OUTPUT_DIR}/analysis"

# ============================================================================
# FUNCTIONS
# ============================================================================

print_header() {
    echo ""
    echo "╔════════════════════════════════════════════════════════════════╗"
    echo "║ $1"
    echo "╚════════════════════════════════════════════════════════════════╝"
    echo ""
}

print_step() {
    echo ""
    echo "→ $1"
    echo ""
}

check_file() {
    if [ ! -f "$1" ]; then
        echo "ERROR: File not found: $1"
        exit 1
    fi
}

check_directory() {
    if [ ! -d "$(dirname "$1")" ]; then
        echo "ERROR: Directory not found: $(dirname "$1")"
        exit 1
    fi
}

# ============================================================================
# MAIN PIPELINE
# ============================================================================

print_header "APTAMER LIBRARY ANALYSIS PIPELINE"

# Get script directory
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
PIPELINE_ROOT="$(dirname "$(dirname "$SCRIPT_DIR")")"

echo "Project Name:      $PROJECT_NAME"
echo "Selection Type:    $SELECTION_TYPE"
echo "Round Number:      $ROUND_NUMBER"
echo "Input File:        $INPUT_FASTQ"
echo "Output Directory:  $OUTPUT_DIR"
echo ""

# ============================================================================
# VALIDATION
# ============================================================================

print_step "Validating inputs..."

if [ ! -f "$INPUT_FASTQ" ]; then
    echo "ERROR: Input FASTQ file not found: $INPUT_FASTQ"
    echo ""
    echo "Please provide a valid FASTQ file as first argument:"
    echo "  bash $0 <input.fastq> <output_directory>"
    exit 1
fi

# Verify Python installation
if ! command -v python3 &> /dev/null; then
    echo "ERROR: Python 3 not found. Please install Python 3.7 or later."
    exit 1
fi

echo "✓ Input file exists"
echo "✓ Python version: $(python3 --version)"

# ============================================================================
# SETUP
# ============================================================================

print_step "Setting up output directory..."

mkdir -p "$OUTPUT_DIR"
mkdir -p "$ANALYSIS_DIR"
mkdir -p "$ANALYSIS_DIR/structures"
mkdir -p "$ANALYSIS_DIR/visualizations"

# Create run metadata
cat > "${OUTPUT_DIR}/run_metadata.json" << EOF
{
    "project_name": "$PROJECT_NAME",
    "selection_type": "$SELECTION_TYPE",
    "round_number": $ROUND_NUMBER,
    "input_file": "$(realpath "$INPUT_FASTQ")",
    "timestamp": "$(date -u +%Y-%m-%dT%H:%M:%SZ)",
    "parameters": {
        "forward_primer": "$FWD_PRIMER",
        "reverse_primer": "$REV_PRIMER",
        "max_mismatches": $MAX_MM,
        "min_length": $MIN_LEN,
        "max_length": $MAX_LEN
    }
}
EOF

echo "✓ Output directories created"
echo "✓ Metadata saved to ${OUTPUT_DIR}/run_metadata.json"

# ============================================================================
# STEP 1: AMPLICON EXTRACTION
# ============================================================================

print_header "STEP 1: AMPLICON EXTRACTION"
print_step "Extracting primer-flanked sequences..."

START_TIME=$(date +%s)

python3 "${PIPELINE_ROOT}/core/find_aptamers.py" \
    --input "$INPUT_FASTQ" \
    --out "$READS_FOUND" \
    --fwd-primer "$FWD_PRIMER" \
    --rev-primer "$REV_PRIMER" \
    --max-mm $MAX_MM \
    --min-len $MIN_LEN \
    --max-len $MAX_LEN

END_TIME=$(date +%s)
STEP_TIME=$((END_TIME - START_TIME))

check_file "$READS_FOUND"
READS_FOUND_COUNT=$(grep -c "^>" "$READS_FOUND" || echo "0")

echo ""
echo "✓ Amplicon extraction complete"
echo "  Amplicons found: $READS_FOUND_COUNT"
echo "  Output file: $READS_FOUND"
echo "  Time: ${STEP_TIME}s"

# ============================================================================
# STEP 2: ABUNDANCE COUNTING
# ============================================================================

print_header "STEP 2: ABUNDANCE COUNTING AND RANKING"
print_step "Counting sequence abundances and calculating RPM..."

START_TIME=$(date +%s)

python3 "${PIPELINE_ROOT}/core/count_aptamers.py" \
    "$READS_FOUND" \
    "$COUNTED" \
    --min-length 20

END_TIME=$(date +%s)
STEP_TIME=$((END_TIME - START_TIME))

check_file "$COUNTED"
UNIQUE_SEQS=$(grep -c "^>" "$COUNTED" || echo "0")

echo ""
echo "✓ Abundance counting complete"
echo "  Unique sequences: $UNIQUE_SEQS"
echo "  Output file: $COUNTED"
echo "  Time: ${STEP_TIME}s"

# Show top sequences
echo ""
echo "Top 5 most abundant sequences:"
head -10 "$COUNTED" | tail -5 | grep "^>" | sed 's/^/  /'

# ============================================================================
# STEP 3: SEQUENCE CLUSTERING
# ============================================================================

print_header "STEP 3: SEQUENCE CLUSTERING"
print_step "Clustering sequences by edit distance..."

START_TIME=$(date +%s)

python3 "${PIPELINE_ROOT}/core/cluster_aptamers.py" \
    "$COUNTED" \
    "$CLUSTERED" \
    --distance 2 \
    --filter 10 \
    --max-clusters 10000

END_TIME=$(date +%s)
STEP_TIME=$((END_TIME - START_TIME))

check_file "$CLUSTERED"
CLUSTER_COUNT=$(grep -c "^>CLUSTER-" "$CLUSTERED" || echo "0")

echo ""
echo "✓ Sequence clustering complete"
echo "  Number of clusters: $CLUSTER_COUNT"
echo "  Output file: $CLUSTERED"
echo "  Time: ${STEP_TIME}s"

# ============================================================================
# STEP 4: STRUCTURE PREDICTION
# ============================================================================

print_header "STEP 4: SECONDARY STRUCTURE PREDICTION"
print_step "Predicting DNA secondary structures..."

# Check if ViennaRNA is available
if ! command -v RNAfold &> /dev/null && ! python3 -c "import RNA" 2>/dev/null; then
    echo "⚠  WARNING: ViennaRNA not found. Skipping structure prediction."
    echo ""
    echo "To enable structure prediction, install ViennaRNA:"
    echo "  conda install -c bioconda viennarna"
    echo ""
    FOLDED=""
else
    START_TIME=$(date +%s)

    python3 "${PIPELINE_ROOT}/structure/fold_full_dataset.py" \
        "$CLUSTERED" \
        --output "$FOLDED" \
        --dna \
        --temp 37

    END_TIME=$(date +%s)
    STEP_TIME=$((END_TIME - START_TIME))

    check_file "$FOLDED"

    echo ""
    echo "✓ Structure prediction complete"
    echo "  Output file: $FOLDED"
    echo "  Time: ${STEP_TIME}s"

    # ========================================================================
    # STEP 5: STRUCTURE ANALYSIS
    # ========================================================================

    print_header "STEP 5: STRUCTURAL ANALYSIS AND VISUALIZATION"
    print_step "Analyzing structural properties..."

    # Check if forgi is available
    if ! python3 -c "import forgi" 2>/dev/null; then
        echo "⚠  WARNING: forgi package not found. Skipping structure analysis."
        echo ""
        echo "To enable structure analysis, install forgi:"
        echo "  pip install forgi"
        echo ""
    else
        START_TIME=$(date +%s)

        python3 "${PIPELINE_ROOT}/structure/analyze_rna_structure_withrules.py" \
            "$FOLDED" \
            --output-dir "$ANALYSIS_DIR" \
            --sampling top \
            --max-seqs 5000

        END_TIME=$(date +%s)
        STEP_TIME=$((END_TIME - START_TIME))

        echo ""
        echo "✓ Structure analysis complete"
        echo "  Output directory: $ANALYSIS_DIR"
        echo "  Time: ${STEP_TIME}s"

        # Show output files
        echo ""
        echo "Generated visualizations:"
        if [ -d "$ANALYSIS_DIR" ]; then
            ls -1 "$ANALYSIS_DIR"/*.png 2>/dev/null | sed 's/^/  /' || echo "  (none yet)"
        fi
    fi
fi

# ============================================================================
# SUMMARY
# ============================================================================

print_header "PIPELINE COMPLETE"

echo "Pipeline Summary:"
echo "  Project:         $PROJECT_NAME"
echo "  Round:           $ROUND_NUMBER"
echo "  Input Reads:     $READS_FOUND_COUNT"
echo "  Unique Seqs:     $UNIQUE_SEQS"
echo "  Clusters:        $CLUSTER_COUNT"
echo ""
echo "Output Files:"
echo "  Amplicons:       $(basename "$READS_FOUND")"
echo "  Counted:         $(basename "$COUNTED")"
echo "  Clustered:       $(basename "$CLUSTERED")"
if [ -n "$FOLDED" ]; then
    echo "  Folded:          $(basename "$FOLDED")"
fi
echo "  Analysis:        $(basename "$ANALYSIS_DIR")"
echo ""
echo "Results Location: $OUTPUT_DIR"
echo ""

# ============================================================================
# NEXT STEPS
# ============================================================================

echo "Next Steps:"
echo ""
echo "1. Review statistics:"
echo "   cat ${OUTPUT_DIR}/run_metadata.json"
echo ""
echo "2. View top sequences:"
echo "   head -20 ${COUNTED}"
echo ""
echo "3. Examine clusters:"
echo "   head -40 ${CLUSTERED}"
echo ""
if [ -n "$FOLDED" ]; then
    echo "4. Check structures:"
    echo "   head -40 ${FOLDED}"
    echo ""
    echo "5. View analysis results:"
    echo "   ls -1 ${ANALYSIS_DIR}/"
    echo ""
    echo "6. For next round:"
    echo "   bash $0 <next_round.fastq> results/Sample_SELEX_Round_2"
fi
echo ""
echo "╔════════════════════════════════════════════════════════════════╗"
echo "║ Analysis complete! Check results in: $OUTPUT_DIR"
echo "╚════════════════════════════════════════════════════════════════╝"
echo ""
