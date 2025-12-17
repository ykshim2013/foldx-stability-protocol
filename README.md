# FoldX Protein Stability Protocol

**A comprehensive, reproducible workflow for predicting protein stability changes (ΔΔG) upon mutation using FoldX.**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![FoldX Version](https://img.shields.io/badge/FoldX-5.0-green.svg)](http://foldxsuite.crg.eu/)

---

## Overview

This repository provides a complete, publication-ready protocol for analyzing the effects of amino acid substitutions on protein stability using FoldX. The workflow is designed to be:

- **Reproducible** - Standardized parameters and documented methodology
- **Scalable** - Batch processing for hundreds of variants
- **Robust** - Multiple replicates with statistical analysis
- **Flexible** - Adaptable to any protein system

### What is FoldX?

FoldX is an empirical force field for predicting the change in free energy (ΔΔG) upon mutation. It evaluates:
- Van der Waals interactions
- Hydrogen bonding networks
- Electrostatic interactions
- Solvation effects
- Conformational entropy

**Key metric:** ΔΔG = ΔG_mutant - ΔG_wildtype (kcal/mol)

---

## Quick Start

```bash
# 1. Clone repository
git clone https://github.com/yourusername/foldx-stability-protocol.git
cd foldx-stability-protocol

# 2. Configure FoldX path
cp config/foldx_config.example.sh config/foldx_config.sh
# Edit config/foldx_config.sh with your FoldX installation path

# 3. Prepare your structure
./scripts/01_repair_structure.sh your_protein.pdb

# 4. Run stability analysis for a single variant
./scripts/02_run_foldx_buildmodel.sh your_protein_Repair.pdb A K135R

# 5. Extract and analyze results
python scripts/03_extract_results.py results/
```

---

## Repository Structure

```
foldx-stability-protocol/
├── README.md                    # This file
├── LICENSE                      # MIT License
├── CITATION.cff                 # Citation information
├── docs/
│   ├── FOLDX_PROTOCOL.md        # Complete methodology documentation
│   ├── INTERPRETATION.md        # Guide to interpreting ΔΔG values
│   ├── TROUBLESHOOTING.md       # Common issues and solutions
│   └── REFERENCES.md            # Key literature references
├── scripts/
│   ├── 01_repair_structure.sh   # Structure preparation
│   ├── 02_run_foldx_buildmodel.sh  # Single variant analysis
│   ├── 03_run_foldx_batch.sh    # Batch processing
│   ├── 04_extract_results.py    # Result extraction
│   ├── 05_statistical_analysis.py  # Statistical summary
│   └── utils/
│       ├── parse_foldx_output.py
│       └── generate_mutation_files.py
├── config/
│   ├── foldx_config.example.sh  # Configuration template
│   └── rotabase.txt             # FoldX rotamer library (if needed)
└── examples/
    ├── input/
    │   ├── example_protein.pdb
    │   └── variant_list.csv
    └── output/
        └── example_results.csv
```

---

## Requirements

### Software
- **FoldX 5.0+** - [Academic license required](http://foldxsuite.crg.eu/)
- **Python 3.8+** - For analysis scripts
- **Bash** - For shell scripts (Linux/macOS/WSL)

### Python Dependencies
```bash
pip install numpy pandas scipy matplotlib
```

### Hardware
- **CPU:** 2+ cores recommended
- **RAM:** 4 GB minimum
- **Storage:** ~100 MB per 100 variants

---

## Workflow Overview

### Step 1: Structure Preparation

FoldX requires optimized structures. The `RepairPDB` command:
- Optimizes hydrogen bonding networks
- Fixes side-chain conformations
- Removes steric clashes

```bash
./scripts/01_repair_structure.sh input.pdb
# Output: input_Repair.pdb
```

### Step 2: Run FoldX BuildModel

For each variant, FoldX:
1. Introduces the mutation
2. Rebuilds the side chain with optimal rotamer
3. Minimizes local energy
4. Calculates ΔΔG relative to wildtype

```bash
# Single variant
./scripts/02_run_foldx_buildmodel.sh structure_Repair.pdb A K135R

# Batch processing
./scripts/03_run_foldx_batch.sh structure_Repair.pdb variants.csv
```

### Step 3: Extract Results

Parse FoldX output files and generate summary statistics:

```bash
python scripts/04_extract_results.py results/ --output summary.csv
```

### Step 4: Statistical Analysis

Calculate summary statistics across replicates:

```bash
python scripts/05_statistical_analysis.py summary.csv --output final_results.csv
```

---

## Interpretation Guide

### ΔΔG Thresholds

| ΔΔG (kcal/mol) | Effect | Interpretation |
|----------------|--------|----------------|
| > 2.0 | Highly destabilizing | Likely pathogenic |
| 1.0 to 2.0 | Moderately destabilizing | Possibly pathogenic |
| -1.0 to 1.0 | Neutral | Benign or VUS |
| < -1.0 | Stabilizing | Likely benign |

### Statistical Reporting

We recommend reporting:
- **Median ± IQR** - Robust against outliers
- **Number of replicates** - Minimum 5, recommended 10
- **95% confidence intervals** - For publication

---

## Configuration

### FoldX Parameters

Edit `config/foldx_config.sh`:

```bash
# Path to FoldX executable
FOLDX_BIN="/path/to/foldx"

# Number of replicates per variant
NUM_REPLICATES=10

# Output directory
OUTPUT_DIR="results"

# Temperature (Kelvin)
TEMPERATURE=298

# pH
PH=7.0

# Ionic strength (M)
IONIC_STRENGTH=0.05
```

### Variant List Format

Create a CSV file with your variants:

```csv
variant,chain,position,wildtype,mutant,classification
K135R,A,135,K,R,pathogenic
A112V,A,112,A,V,benign
D910G,A,910,D,G,pathogenic
```

---

## Best Practices

### Structure Quality
- Use high-resolution structures (< 2.5 Å for X-ray)
- Ensure mutation sites are well-resolved (no missing atoms)
- For AlphaFold models, check pLDDT > 70 at mutation site

### Analysis Design
- **Multiple replicates:** Run ≥10 replicates per variant
- **Multiple conformations:** Use structural ensembles when available
- **Biological context:** Analyze both monomer and complex if relevant

### Quality Control
- Check wildtype controls (WT→WT should give ΔΔG ≈ 0)
- Flag variants with high variance (IQR > 3.0)
- Cross-validate with experimental data when available

---

## Citation

If you use this protocol, please cite:

**FoldX:**
> Delgado J, Radusky LG, Cianferoni D, Serrano L. FoldX 5.0: working with RNA, small molecules and a new graphical interface. *Bioinformatics*. 2019;35(20):4168-4169. doi:10.1093/bioinformatics/btz184

**Original FoldX force field:**
> Schymkowitz J, Borg J, Stricher F, Nys R, Rousseau F, Serrano L. The FoldX web server: an online force field. *Nucleic Acids Res*. 2005;33(Web Server issue):W382-8. doi:10.1093/nar/gki387

---

## License

This project is licensed under the MIT License - see [LICENSE](LICENSE) for details.

**Note:** FoldX itself requires a separate academic license from http://foldxsuite.crg.eu/

---

## Contributing

Contributions are welcome! Please see [CONTRIBUTING.md](docs/CONTRIBUTING.md) for guidelines.

---

## Support

- **Issues:** [GitHub Issues](https://github.com/yourusername/foldx-stability-protocol/issues)
- **FoldX Support:** http://foldxsuite.crg.eu/
- **Documentation:** See [docs/](docs/) folder

---

## Acknowledgments

- FoldX team at CRG Barcelona
- Contributors to this protocol
