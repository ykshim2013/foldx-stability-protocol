#!/bin/bash
#===============================================================================
# FoldX BuildModel - Single Variant Analysis
#===============================================================================
# This script runs FoldX BuildModel for a single variant.
#
# Usage: ./02_run_foldx_buildmodel.sh <structure.pdb> <chain> <variant> [replicates]
#
# Arguments:
#   structure.pdb - Repaired PDB structure (from RepairPDB)
#   chain         - Chain ID (e.g., A, B)
#   variant       - Variant in format: K135R (WT_AA + Position + Mutant_AA)
#   replicates    - Number of replicates (default: 10)
#
# Output: results/<variant>/Dif_*.fxout containing ΔΔG values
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
FOLDX_BIN="${FOLDX_BIN:-foldx}"
NUM_REPLICATES="${NUM_REPLICATES:-10}"
OUTPUT_BASE="${OUTPUT_DIR:-results}"

# Parse arguments
STRUCTURE="$1"
CHAIN="$2"
VARIANT="$3"
REPLICATES="${4:-$NUM_REPLICATES}"

# Validate arguments
if [ -z "$STRUCTURE" ] || [ -z "$CHAIN" ] || [ -z "$VARIANT" ]; then
    echo "Usage: $0 <structure.pdb> <chain> <variant> [replicates]"
    echo ""
    echo "Arguments:"
    echo "  structure.pdb - Repaired PDB structure"
    echo "  chain         - Chain ID (e.g., A)"
    echo "  variant       - Variant (e.g., K135R)"
    echo "  replicates    - Number of replicates (default: $NUM_REPLICATES)"
    echo ""
    echo "Examples:"
    echo "  $0 protein_Repair.pdb A K135R"
    echo "  $0 protein_Repair.pdb A K135R 20"
    exit 1
fi

if [ ! -f "$STRUCTURE" ]; then
    echo "Error: Structure file not found: $STRUCTURE"
    exit 1
fi

# Parse variant
if [[ ! "$VARIANT" =~ ^[A-Z][0-9]+[A-Z]$ ]]; then
    echo "Error: Invalid variant format: $VARIANT"
    echo "Expected format: K135R (WT_AA + Position + Mutant_AA)"
    exit 1
fi

WT_AA="${VARIANT:0:1}"
MUT_AA="${VARIANT: -1}"
POSITION="${VARIANT:1:-1}"

# Verify wildtype residue exists in structure
FOUND_RES=$(grep "^ATOM" "$STRUCTURE" | awk -v pos="$POSITION" -v chain="$CHAIN" \
    '{if (substr($0, 22, 1) == chain && substr($0, 23, 4)+0 == pos) print substr($0, 18, 3)}' | head -1)

if [ -z "$FOUND_RES" ]; then
    echo "Error: Position $POSITION not found in chain $CHAIN"
    exit 1
fi

# Amino acid code mapping
declare -A AA_CODES
AA_CODES=([ALA]=A [CYS]=C [ASP]=D [GLU]=E [PHE]=F [GLY]=G [HIS]=H [ILE]=I [LYS]=K
          [LEU]=L [MET]=M [ASN]=N [PRO]=P [GLN]=Q [ARG]=R [SER]=S [THR]=T [VAL]=V
          [TRP]=W [TYR]=Y)

FOUND_AA=""
for code in "${!AA_CODES[@]}"; do
    if [ "$code" = "$FOUND_RES" ]; then
        FOUND_AA="${AA_CODES[$code]}"
        break
    fi
done

if [ "$FOUND_AA" != "$WT_AA" ]; then
    echo "Warning: Expected $WT_AA at position $POSITION, found $FOUND_RES ($FOUND_AA)"
    echo "Continuing with found residue..."
    WT_AA="$FOUND_AA"
fi

# Setup output directory
OUTPUT_DIR="${OUTPUT_BASE}/${VARIANT}"
mkdir -p "$OUTPUT_DIR"

# Get absolute paths
STRUCTURE_ABS="$(cd "$(dirname "$STRUCTURE")" && pwd)/$(basename "$STRUCTURE")"
OUTPUT_DIR_ABS="$(cd "$OUTPUT_DIR" && pwd)"

echo "============================================================"
echo "FoldX BuildModel - Variant Analysis"
echo "============================================================"
echo "Structure:  $STRUCTURE"
echo "Variant:    $CHAIN:$WT_AA$POSITION$MUT_AA"
echo "Replicates: $REPLICATES"
echo "Output:     $OUTPUT_DIR"
echo "============================================================"

# Create mutation file
# FoldX format: {CHAIN}{WT_AA}{POSITION}{MUT_AA};
MUTATION="${CHAIN}${WT_AA}${POSITION}${MUT_AA};"
echo "$MUTATION" > "$OUTPUT_DIR_ABS/individual_list.txt"
echo "Mutation file: $MUTATION"

# Create temporary working directory
WORK_DIR=$(mktemp -d)
trap "rm -rf $WORK_DIR" EXIT

# Copy files to working directory
cp "$STRUCTURE_ABS" "$WORK_DIR/"
cp "$OUTPUT_DIR_ABS/individual_list.txt" "$WORK_DIR/"

# Run FoldX BuildModel
echo ""
echo "Running FoldX BuildModel..."
cd "$WORK_DIR"

STRUCTURE_NAME=$(basename "$STRUCTURE")

"$FOLDX_BIN" --command=BuildModel \
             --pdb="$STRUCTURE_NAME" \
             --mutant-file=individual_list.txt \
             --numberOfRuns=$REPLICATES \
             --output-dir=. \
             > foldx.log 2>&1

# Check for success
DIF_FILE=$(ls Dif_*.fxout 2>/dev/null | head -1)
if [ -z "$DIF_FILE" ]; then
    echo ""
    echo "✗ FoldX BuildModel failed"
    cp foldx.log "$OUTPUT_DIR_ABS/"
    echo "Check log: $OUTPUT_DIR/foldx.log"
    tail -20 foldx.log
    exit 1
fi

# Copy results to output directory
cp *.fxout "$OUTPUT_DIR_ABS/" 2>/dev/null || true
cp foldx.log "$OUTPUT_DIR_ABS/"

# Parse ΔΔG values
echo ""
echo "Extracting ΔΔG values..."

DDG_VALUES=$(awk 'NR>1 && NF>1 {print $2}' "$DIF_FILE" | grep -E '^-?[0-9]+\.?[0-9]*$' || true)

if [ -z "$DDG_VALUES" ]; then
    echo "Warning: Could not parse ΔΔG values from $DIF_FILE"
    cp "$DIF_FILE" "$OUTPUT_DIR_ABS/"
    exit 0
fi

# Calculate statistics
N_VALUES=$(echo "$DDG_VALUES" | wc -l | tr -d ' ')

MEAN=$(echo "$DDG_VALUES" | awk '{sum+=$1} END {printf "%.3f", sum/NR}')
MEDIAN=$(echo "$DDG_VALUES" | sort -n | awk '{a[NR]=$1} END {
    if (NR%2) print a[(NR+1)/2]
    else print (a[NR/2]+a[NR/2+1])/2
}')
SD=$(echo "$DDG_VALUES" | awk -v mean="$MEAN" '{sum+=($1-mean)^2} END {printf "%.3f", sqrt(sum/(NR-1))}')

# Calculate IQR
Q1=$(echo "$DDG_VALUES" | sort -n | awk '{a[NR]=$1} END {print a[int(NR*0.25)+1]}')
Q3=$(echo "$DDG_VALUES" | sort -n | awk '{a[NR]=$1} END {print a[int(NR*0.75)+1]}')
IQR=$(echo "$Q3 - $Q1" | bc -l 2>/dev/null || echo "N/A")

echo ""
echo "============================================================"
echo "Results: $VARIANT"
echo "============================================================"
echo "Replicates:    $N_VALUES"
echo "ΔΔG Mean:      $MEAN kcal/mol"
echo "ΔΔG Median:    $MEDIAN kcal/mol"
echo "ΔΔG SD:        $SD kcal/mol"
echo "ΔΔG IQR:       $IQR kcal/mol"
echo ""

# Interpretation
if (( $(echo "$MEDIAN > 2.0" | bc -l) )); then
    echo "Interpretation: HIGHLY DESTABILIZING (likely pathogenic)"
elif (( $(echo "$MEDIAN > 1.0" | bc -l) )); then
    echo "Interpretation: MODERATELY DESTABILIZING (possibly pathogenic)"
elif (( $(echo "$MEDIAN < -1.0" | bc -l) )); then
    echo "Interpretation: STABILIZING (likely benign)"
else
    echo "Interpretation: NEUTRAL (VUS or benign)"
fi

echo ""
echo "============================================================"

# Save summary
cat > "$OUTPUT_DIR_ABS/summary.txt" << EOF
FoldX BuildModel Analysis Summary
=================================
Variant: $VARIANT ($CHAIN:$WT_AA$POSITION$MUT_AA)
Structure: $(basename "$STRUCTURE")
Date: $(date '+%Y-%m-%d %H:%M:%S')

Statistics (n=$N_VALUES replicates):
  Mean ± SD:    $MEAN ± $SD kcal/mol
  Median:       $MEDIAN kcal/mol
  IQR:          $IQR kcal/mol

Raw ΔΔG values:
$(echo "$DDG_VALUES" | awk '{printf "  %.3f\n", $1}')
EOF

echo "Summary saved: $OUTPUT_DIR/summary.txt"
