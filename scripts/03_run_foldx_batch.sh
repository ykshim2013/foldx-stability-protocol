#!/bin/bash
#===============================================================================
# FoldX Batch Processing - Multiple Variants
#===============================================================================
# This script runs FoldX BuildModel for multiple variants from a file.
#
# Usage: ./03_run_foldx_batch.sh <structure.pdb> <variants.csv> [options]
#
# Variant file format (CSV):
#   variant,chain,classification
#   K135R,A,pathogenic
#   A112V,A,benign
#
# Or simple format (one variant per line):
#   K135R
#   A112V
#===============================================================================

set -e

# Configuration
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${SCRIPT_DIR}/../config/foldx_config.sh"

# Load configuration
if [ -f "$CONFIG_FILE" ]; then
    source "$CONFIG_FILE"
fi

# Default values
DEFAULT_CHAIN="${DEFAULT_CHAIN:-A}"
NUM_REPLICATES="${NUM_REPLICATES:-10}"
MAX_PARALLEL="${MAX_PARALLEL:-1}"
OUTPUT_DIR="${OUTPUT_DIR:-results}"

# Parse arguments
STRUCTURE=""
VARIANT_FILE=""
PARALLEL=false

show_help() {
    echo "Usage: $0 <structure.pdb> <variants.csv> [options]"
    echo ""
    echo "Arguments:"
    echo "  structure.pdb  - Repaired PDB structure"
    echo "  variants.csv   - File with variant list"
    echo ""
    echo "Options:"
    echo "  -c, --chain CHAIN      Default chain ID (default: $DEFAULT_CHAIN)"
    echo "  -r, --replicates N     Number of replicates (default: $NUM_REPLICATES)"
    echo "  -p, --parallel N       Run N variants in parallel (default: 1)"
    echo "  -o, --output DIR       Output directory (default: $OUTPUT_DIR)"
    echo "  -h, --help             Show this help message"
    echo ""
    echo "Variant file formats:"
    echo "  CSV: variant,chain,classification"
    echo "  TXT: one variant per line (e.g., K135R)"
}

while [[ $# -gt 0 ]]; do
    case $1 in
        -c|--chain)
            DEFAULT_CHAIN="$2"
            shift 2
            ;;
        -r|--replicates)
            NUM_REPLICATES="$2"
            shift 2
            ;;
        -p|--parallel)
            MAX_PARALLEL="$2"
            PARALLEL=true
            shift 2
            ;;
        -o|--output)
            OUTPUT_DIR="$2"
            shift 2
            ;;
        -h|--help)
            show_help
            exit 0
            ;;
        *)
            if [ -z "$STRUCTURE" ]; then
                STRUCTURE="$1"
            elif [ -z "$VARIANT_FILE" ]; then
                VARIANT_FILE="$1"
            else
                echo "Unknown option: $1"
                show_help
                exit 1
            fi
            shift
            ;;
    esac
done

# Validate arguments
if [ -z "$STRUCTURE" ] || [ -z "$VARIANT_FILE" ]; then
    show_help
    exit 1
fi

if [ ! -f "$STRUCTURE" ]; then
    echo "Error: Structure file not found: $STRUCTURE"
    exit 1
fi

if [ ! -f "$VARIANT_FILE" ]; then
    echo "Error: Variant file not found: $VARIANT_FILE"
    exit 1
fi

# Create output directory
mkdir -p "$OUTPUT_DIR"

echo "============================================================"
echo "FoldX Batch Processing"
echo "============================================================"
echo "Structure:    $STRUCTURE"
echo "Variants:     $VARIANT_FILE"
echo "Chain:        $DEFAULT_CHAIN"
echo "Replicates:   $NUM_REPLICATES"
echo "Parallel:     $MAX_PARALLEL"
echo "Output:       $OUTPUT_DIR"
echo "============================================================"

# Parse variant file
VARIANTS=()
CHAINS=()
CLASSIFICATIONS=()

# Detect file format
HEADER=$(head -1 "$VARIANT_FILE")
if [[ "$HEADER" == *","* ]] && [[ "$HEADER" == *"variant"* ]]; then
    # CSV format with header
    echo "Detected: CSV format"
    while IFS=',' read -r variant chain classification; do
        # Skip header
        [[ "$variant" == "variant" ]] && continue
        # Skip empty lines
        [[ -z "$variant" ]] && continue

        VARIANTS+=("$variant")
        CHAINS+=("${chain:-$DEFAULT_CHAIN}")
        CLASSIFICATIONS+=("${classification:-unknown}")
    done < "$VARIANT_FILE"
else
    # Simple format (one variant per line)
    echo "Detected: Simple text format"
    while IFS= read -r line; do
        # Skip empty lines and comments
        [[ -z "$line" || "$line" == \#* ]] && continue

        # Handle CSV without header
        if [[ "$line" == *","* ]]; then
            IFS=',' read -r variant chain classification <<< "$line"
            VARIANTS+=("$variant")
            CHAINS+=("${chain:-$DEFAULT_CHAIN}")
            CLASSIFICATIONS+=("${classification:-unknown}")
        else
            VARIANTS+=("$line")
            CHAINS+=("$DEFAULT_CHAIN")
            CLASSIFICATIONS+=("unknown")
        fi
    done < "$VARIANT_FILE"
fi

TOTAL_VARIANTS=${#VARIANTS[@]}
echo "Total variants: $TOTAL_VARIANTS"
echo ""

if [ "$TOTAL_VARIANTS" -eq 0 ]; then
    echo "Error: No variants found in $VARIANT_FILE"
    exit 1
fi

# Create results log
LOG_FILE="$OUTPUT_DIR/batch_processing.log"
echo "FoldX Batch Processing Log" > "$LOG_FILE"
echo "Started: $(date)" >> "$LOG_FILE"
echo "Structure: $STRUCTURE" >> "$LOG_FILE"
echo "Variants: $TOTAL_VARIANTS" >> "$LOG_FILE"
echo "" >> "$LOG_FILE"

# Function to process single variant
process_variant() {
    local idx=$1
    local variant="${VARIANTS[$idx]}"
    local chain="${CHAINS[$idx]}"
    local classification="${CLASSIFICATIONS[$idx]}"

    echo "[$((idx+1))/$TOTAL_VARIANTS] Processing: $variant (chain $chain)"

    # Run single variant script
    "$SCRIPT_DIR/02_run_foldx_buildmodel.sh" \
        "$STRUCTURE" "$chain" "$variant" "$NUM_REPLICATES" \
        > "$OUTPUT_DIR/${variant}/buildmodel.log" 2>&1

    local exit_code=$?
    if [ $exit_code -eq 0 ]; then
        echo "  ✓ $variant completed"
        echo "$variant,$chain,$classification,SUCCESS" >> "$LOG_FILE"
    else
        echo "  ✗ $variant failed"
        echo "$variant,$chain,$classification,FAILED" >> "$LOG_FILE"
    fi

    return $exit_code
}

# Export for parallel execution
export -f process_variant
export SCRIPT_DIR STRUCTURE NUM_REPLICATES OUTPUT_DIR LOG_FILE
export VARIANTS CHAINS CLASSIFICATIONS TOTAL_VARIANTS

# Process variants
START_TIME=$(date +%s)
SUCCESSFUL=0
FAILED=0

if [ "$PARALLEL" = true ] && [ "$MAX_PARALLEL" -gt 1 ]; then
    echo "Running in parallel mode (max $MAX_PARALLEL jobs)..."
    echo ""

    # Create job file
    JOB_FILE=$(mktemp)
    for ((i=0; i<TOTAL_VARIANTS; i++)); do
        echo "$i" >> "$JOB_FILE"
    done

    # Run in parallel using xargs
    cat "$JOB_FILE" | xargs -P "$MAX_PARALLEL" -I {} bash -c 'process_variant {}'

    rm "$JOB_FILE"
else
    echo "Running in sequential mode..."
    echo ""

    for ((i=0; i<TOTAL_VARIANTS; i++)); do
        process_variant $i
        if [ $? -eq 0 ]; then
            ((SUCCESSFUL++))
        else
            ((FAILED++))
        fi
    done
fi

END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))

echo ""
echo "============================================================"
echo "Batch Processing Complete"
echo "============================================================"
echo "Total variants: $TOTAL_VARIANTS"
echo "Successful:     $SUCCESSFUL"
echo "Failed:         $FAILED"
echo "Time elapsed:   $((ELAPSED / 60)) min $((ELAPSED % 60)) sec"
echo ""
echo "Results: $OUTPUT_DIR/"
echo "Log:     $LOG_FILE"
echo "============================================================"

echo "" >> "$LOG_FILE"
echo "Completed: $(date)" >> "$LOG_FILE"
echo "Successful: $SUCCESSFUL / $TOTAL_VARIANTS" >> "$LOG_FILE"
echo "Elapsed: $ELAPSED seconds" >> "$LOG_FILE"

# Generate summary CSV
echo ""
echo "Generating summary..."
python3 "$SCRIPT_DIR/04_extract_results.py" "$OUTPUT_DIR" \
    --output "$OUTPUT_DIR/foldx_results_summary.csv" 2>/dev/null || true

if [ -f "$OUTPUT_DIR/foldx_results_summary.csv" ]; then
    echo "Summary saved: $OUTPUT_DIR/foldx_results_summary.csv"
fi
