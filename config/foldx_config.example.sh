#!/bin/bash
#===============================================================================
# FoldX Configuration File
#===============================================================================
# Copy this file to foldx_config.sh and edit with your settings:
#   cp foldx_config.example.sh foldx_config.sh
#   nano foldx_config.sh
#===============================================================================

#-------------------------------------------------------------------------------
# FoldX Installation
#-------------------------------------------------------------------------------
# Path to FoldX executable
# Example paths:
#   Linux:  /home/user/software/foldx/foldx
#   macOS:  /Users/user/software/foldx/foldx
#   WSL:    /mnt/c/foldx/foldx.exe
export FOLDX_BIN="/path/to/foldx"

# Path to rotamer library (optional - FoldX uses built-in by default)
# export ROTABASE="/path/to/rotabase.txt"

#-------------------------------------------------------------------------------
# Analysis Parameters
#-------------------------------------------------------------------------------
# Number of replicates per variant
# Recommended: 10 for production, 3-5 for testing
export NUM_REPLICATES=10

# Default chain ID (used if not specified)
export DEFAULT_CHAIN="A"

# Output directory
export OUTPUT_DIR="results"

#-------------------------------------------------------------------------------
# FoldX Parameters (Advanced)
#-------------------------------------------------------------------------------
# Temperature in Kelvin (default: 298)
export TEMPERATURE=298

# pH (default: 7.0)
export PH=7.0

# Ionic strength in Molar (default: 0.05)
export IONIC_STRENGTH=0.05

# VdW design (0-2, default: 2)
export VDW_DESIGN=2

#-------------------------------------------------------------------------------
# Parallel Processing
#-------------------------------------------------------------------------------
# Maximum parallel jobs for batch processing
export MAX_PARALLEL=4

#-------------------------------------------------------------------------------
# Logging
#-------------------------------------------------------------------------------
# Log level: 0=quiet, 1=normal, 2=verbose
export LOG_LEVEL=1
