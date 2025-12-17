#!/bin/bash
#===============================================================================
# FoldX RepairPDB - Structure Preparation
#===============================================================================
# This script prepares a PDB structure for FoldX analysis by running RepairPDB.
# RepairPDB optimizes hydrogen bonding networks and fixes steric clashes.
#
# Usage: ./01_repair_structure.sh <input.pdb> [output_dir]
#
# Output: <input>_Repair.pdb in the specified output directory
#===============================================================================

set -e  # Exit on error

# Configuration
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${SCRIPT_DIR}/../config/foldx_config.sh"

# Load configuration
if [ -f "$CONFIG_FILE" ]; then
    source "$CONFIG_FILE"
else
    echo "Warning: Config file not found. Using default settings."
    FOLDX_BIN="${FOLDX_BIN:-foldx}"
fi

# Parse arguments
INPUT_PDB="$1"
OUTPUT_DIR="${2:-.}"

# Validate input
if [ -z "$INPUT_PDB" ]; then
    echo "Usage: $0 <input.pdb> [output_dir]"
    echo ""
    echo "Arguments:"
    echo "  input.pdb    - Input PDB structure file"
    echo "  output_dir   - Output directory (default: current directory)"
    echo ""
    echo "Example:"
    echo "  $0 my_protein.pdb structures/"
    exit 1
fi

if [ ! -f "$INPUT_PDB" ]; then
    echo "Error: Input file not found: $INPUT_PDB"
    exit 1
fi

# Check FoldX is available
if ! command -v "$FOLDX_BIN" &> /dev/null && [ ! -f "$FOLDX_BIN" ]; then
    echo "Error: FoldX not found at: $FOLDX_BIN"
    echo "Please set FOLDX_BIN in config/foldx_config.sh"
    exit 1
fi

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Get absolute paths
INPUT_PDB_ABS="$(cd "$(dirname "$INPUT_PDB")" && pwd)/$(basename "$INPUT_PDB")"
OUTPUT_DIR_ABS="$(cd "$OUTPUT_DIR" && pwd)"

# Extract base name
BASENAME=$(basename "$INPUT_PDB" .pdb)

echo "============================================================"
echo "FoldX RepairPDB - Structure Preparation"
echo "============================================================"
echo "Input:  $INPUT_PDB"
echo "Output: $OUTPUT_DIR/${BASENAME}_Repair.pdb"
echo "============================================================"

# Create temporary working directory
WORK_DIR=$(mktemp -d)
trap "rm -rf $WORK_DIR" EXIT

# Copy input to working directory
cp "$INPUT_PDB_ABS" "$WORK_DIR/"

# Run RepairPDB
echo "Running RepairPDB..."
cd "$WORK_DIR"

"$FOLDX_BIN" --command=RepairPDB \
             --pdb="$(basename "$INPUT_PDB")" \
             --output-dir=. \
             --clean-mode=3 \
             > repair.log 2>&1

# Check output
REPAIRED_PDB="${BASENAME}_Repair.pdb"
if [ -f "$REPAIRED_PDB" ]; then
    cp "$REPAIRED_PDB" "$OUTPUT_DIR_ABS/"
    cp repair.log "$OUTPUT_DIR_ABS/${BASENAME}_repair.log"
    echo ""
    echo "✓ RepairPDB completed successfully"
    echo "  Output: $OUTPUT_DIR/${BASENAME}_Repair.pdb"
    echo "  Log:    $OUTPUT_DIR/${BASENAME}_repair.log"
else
    echo ""
    echo "✗ RepairPDB failed"
    echo "  Check log: $WORK_DIR/repair.log"
    cat repair.log
    exit 1
fi

# Verify structure
echo ""
echo "Structure verification:"
ATOM_COUNT=$(grep -c "^ATOM" "$OUTPUT_DIR_ABS/$REPAIRED_PDB" || echo "0")
HETATM_COUNT=$(grep -c "^HETATM" "$OUTPUT_DIR_ABS/$REPAIRED_PDB" || echo "0")
CHAIN_COUNT=$(grep "^ATOM" "$OUTPUT_DIR_ABS/$REPAIRED_PDB" | awk '{print substr($0, 22, 1)}' | sort -u | wc -l | tr -d ' ')

echo "  ATOM records:   $ATOM_COUNT"
echo "  HETATM records: $HETATM_COUNT"
echo "  Chains:         $CHAIN_COUNT"

echo ""
echo "============================================================"
echo "Next step: Run FoldX BuildModel with 02_run_foldx_buildmodel.sh"
echo "============================================================"
