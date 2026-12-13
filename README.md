# FoldX Protein Stability Protocol

**A comprehensive, reproducible workflow for predicting protein stability changes (ΔΔG) upon mutation using FoldX.**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![FoldX Version](https://img.shields.io/badge/FoldX-5.1%20tested-green.svg)](http://foldxsuite.crg.eu/)

---

## Validated pipeline (v2.0, recommended)

[`skill/foldx-analysis/`](skill/foldx-analysis/) is a tested Python pipeline (RepairPDB → mutation
files with a wild-type check → BuildModel → parsing). It can also be installed as a Claude Code
skill. See [`skill/foldx-analysis/SKILL.md`](skill/foldx-analysis/SKILL.md) for the full workflow.

```bash
cd skill/foldx-analysis
export FOLDX=/path/to/foldx                       # or pass --foldx to each script
python3 scripts/run_foldx_repairpdb.py --input protein.pdb
python3 scripts/generate_foldx_mutations.py --variants variants.csv --output muts \
        --pdb protein_Repair.pdb                  # columns: wt_aa,position,mut_aa[,chain]
python3 scripts/run_foldx_buildmodel.py --structure protein_Repair.pdb --mutation-dir muts \
        --output results --workers 4              # 5 runs per variant
python3 scripts/parse_foldx_results.py --foldx-dir results --output ddg.csv
python3 -m unittest discover -s tests -v          # 19 tests, FoldX not required
```

What the validation covers (FoldX 5.1, macOS; details in `SKILL.md`):
- **Parser**: 19 unit tests on real FoldX 5.1 output. On 247 SCN1A variants the results matched a
  separately written parser (241/241 within rounding, r = 1.000000; same 6 FoldX failures).
- **Reproducibility**: fresh BuildModel runs reproduced stored per-run ΔΔG exactly (max |diff| = 0).
- **Wild-type check**: flagged exactly the 6 SCN1A variants FoldX rejected ("Specified residue not
  found"). It stops these before FoldX runs.
- **Reuse**: a clean copy ran end to end from another directory on a new protein (ZFHX3, PDB 2DA1).
- **Not validated**: accuracy against experimental ΔΔG. Benchmark (e.g. S669; Pancotti et al.
  2022) before citing predictive performance.

Changes from v1 are listed in [CHANGELOG.md](CHANGELOG.md). The v1 shell workflow below is kept
for reference.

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

## Quick Start (v1 shell workflow)

```bash
# 1. Clone repository
git clone https://github.com/ykshim2013/foldx-stability-protocol.git
cd foldx-stability-protocol

# 2. Configure FoldX path
cp config/foldx_config.example.sh config/foldx_config.sh
# Edit config/foldx_config.sh with your FoldX installation path

# 3. Prepare your structure
./scripts/01_repair_structure.sh your_protein.pdb

# 4. Run stability analysis for a single variant
./scripts/02_run_foldx_buildmodel.sh your_protein_Repair.pdb A K135R

# 5. Extract and analyze results
python scripts/04_extract_results.py results/
```

---

## Repository Structure

```
foldx-stability-protocol/
├── README.md                    # This file
├── LICENSE                      # MIT License
├── CITATION.cff                 # Citation information
├── CHANGELOG.md                 # Version history
├── skill/foldx-analysis/        # v2 validated pipeline (see above)
│   ├── SKILL.md                 # Workflow, validation record, references
│   ├── scripts/                 # repair, mutation files + WT check, BuildModel, parser
│   ├── references/              # FoldX 5.1 parameters, commands, file formats
│   └── tests/                   # unit tests, real FoldX fixtures, full regression script
├── docs/                        # v1 documentation
│   ├── FOLDX_PROTOCOL.md
│   ├── INTERPRETATION.md
│   ├── TROUBLESHOOTING.md
│   └── CONTRIBUTING.md
├── scripts/                     # v1 shell workflow
│   ├── 01_repair_structure.sh
│   ├── 02_run_foldx_buildmodel.sh
│   ├── 03_run_foldx_batch.sh
│   ├── 04_extract_results.py
│   └── 05_statistical_analysis.py
├── config/
│   └── foldx_config.example.sh
└── examples/input/variant_list.csv
```

---

## Requirements

### Software
- **FoldX 5.0+** - [Academic license required](http://foldxsuite.crg.eu/) (v2 pipeline tested with FoldX 5.1)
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

### ΔΔG and pathogenicity

The v1 table that mapped ΔΔG ranges to "likely pathogenic" or "likely benign" has been removed.
Destabilization is only one disease mechanism. In a test of 13 stability predictors, FoldX was
the best at separating pathogenic from benign variants. Still, its usefulness varied widely
between proteins, and it was inferior to the best general variant effect predictors. The authors
attribute this mainly to pathogenic mechanisms other than destabilization (Gerasimavicius et al.
2020). Accuracy against experimental ΔΔG also depends on the benchmark set (Pancotti et al. 2022).
Report ΔΔG as a continuous value with its SD and number of runs, and do not use it alone for
variant classification.

- Gerasimavicius L, Liu X, Marsh JA. Identification of pathogenic missense mutations using protein
  stability predictors. *Sci Rep*. 2020;10:15387. doi:10.1038/s41598-020-72404-w
- Pancotti C, Benevenuta S, Birolo G, et al. Predicting protein stability changes upon
  single-point mutation: a thorough comparison of the available tools on a new dataset.
  *Brief Bioinform*. 2022;23(2):bbab555. doi:10.1093/bib/bbab555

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

- **Issues:** [GitHub Issues](https://github.com/ykshim2013/foldx-stability-protocol/issues)
- **FoldX Support:** http://foldxsuite.crg.eu/
- **Documentation:** See [docs/](docs/) folder

---

## Acknowledgments

- FoldX team at CRG Barcelona
- Contributors to this protocol
