# FoldX Stability Analysis Protocol

**Version:** 2.0
**Last Updated:** December 2025
**FoldX Version:** 5.0+

---

## Table of Contents

1. [Introduction](#introduction)
2. [Prerequisites](#prerequisites)
3. [Structure Preparation](#structure-preparation)
4. [FoldX Commands](#foldx-commands)
5. [Running the Analysis](#running-the-analysis)
6. [Output Files](#output-files)
7. [Statistical Analysis](#statistical-analysis)
8. [Advanced Topics](#advanced-topics)
9. [Publication Methods Template](#publication-methods-template)

---

## Introduction

### What is ΔΔG?

ΔΔG (delta-delta-G) represents the change in protein stability upon mutation:

```
ΔΔG = ΔG_mutant - ΔG_wildtype
```

Where:
- **ΔG** = Gibbs free energy of folding
- **Positive ΔΔG** = Destabilizing mutation (less stable)
- **Negative ΔΔG** = Stabilizing mutation (more stable)

### FoldX Energy Function

FoldX calculates total energy as the sum of:

```
E_total = E_vdw + E_solvation + E_hbond + E_electrostatic +
          E_entropy + E_backbone + E_water + E_disulfide
```

| Energy Term | Description |
|-------------|-------------|
| `backbone_hbond` | Backbone-backbone hydrogen bonds |
| `sidechain_hbond` | Sidechain hydrogen bonds |
| `van_der_waals` | Van der Waals interactions |
| `electrostatics` | Electrostatic interactions |
| `solvation_polar` | Polar solvation energy |
| `solvation_hydrophobic` | Hydrophobic solvation energy |
| `entropy_sidechain` | Sidechain conformational entropy |
| `entropy_mainchain` | Backbone entropy |
| `water_bridges` | Water-mediated interactions |
| `disulfide` | Disulfide bond energy |

---

## Prerequisites

### Software Requirements

| Software | Version | Purpose |
|----------|---------|---------|
| FoldX | 5.0+ | Stability calculations |
| Python | 3.8+ | Analysis scripts |
| BioPython | 1.80+ | Structure manipulation (optional) |
| NumPy | 1.20+ | Numerical analysis |
| Pandas | 1.3+ | Data handling |

### Obtaining FoldX

1. Visit http://foldxsuite.crg.eu/
2. Register for academic license
3. Download and extract to your system
4. Add to PATH or note the installation directory

### Directory Setup

```bash
# Create working directory
mkdir -p foldx_analysis/{structures,variants,results,logs}
cd foldx_analysis

# Create configuration file
cat > foldx_config.sh << 'EOF'
export FOLDX_BIN="/path/to/foldx"
export NUM_REPLICATES=10
export TEMPERATURE=298
export PH=7.0
export IONIC_STRENGTH=0.05
EOF

source foldx_config.sh
```

---

## Structure Preparation

### Input Structure Requirements

**Quality Criteria:**
- Resolution ≤ 3.0 Å (X-ray) or ≤ 4.0 Å (cryo-EM)
- Complete backbone (N, Cα, C, O) for all residues of interest
- No significant clashes (< 0.4 Å overlap)
- Appropriate protonation state

**Supported Formats:**
- PDB format (recommended)
- mmCIF (convert to PDB first)

### Step 1: Verify Chain and Numbering

```bash
# Check chain IDs
grep "^ATOM" structure.pdb | awk '{print substr($0, 22, 1)}' | sort | uniq -c

# Check residue range
grep "^ATOM" structure.pdb | awk '{print substr($0, 23, 4)+0}' | sort -n | uniq | head -5
grep "^ATOM" structure.pdb | awk '{print substr($0, 23, 4)+0}' | sort -n | uniq | tail -5

# Verify specific residue exists (e.g., position 135)
grep "^ATOM" structure.pdb | awk '{if (substr($0, 23, 4)+0 == 135) print}'
```

### Step 2: Handle Numbering Offsets

If using PDB structures with different numbering than reference sequence:

```python
# Example: Map UniProt to PDB numbering
# UniProt position 135 → PDB position 178
# Offset = +43

def convert_position(uniprot_pos, offset):
    """Convert UniProt position to PDB numbering."""
    return uniprot_pos + offset

# Apply to variant list
pdb_position = convert_position(135, 43)  # Returns 178
```

### Step 3: Run RepairPDB

RepairPDB optimizes the structure before mutation modeling:

```bash
# Basic repair
$FOLDX_BIN --command=RepairPDB \
           --pdb=structure.pdb \
           --output-dir=structures/

# Output: structure_Repair.pdb

# Verify repair completed
if [ -f "structures/structure_Repair.pdb" ]; then
    echo "RepairPDB completed successfully"
else
    echo "ERROR: RepairPDB failed"
    exit 1
fi
```

**What RepairPDB does:**
1. Optimizes hydrogen bonding network
2. Fixes bad rotamers using Dunbrack library
3. Resolves steric clashes
4. Adds missing hydrogens

**When to re-run RepairPDB:**
- After any manual structure editing
- If using a new conformational ensemble member
- When changing pH/ionic strength parameters

---

## FoldX Commands

### BuildModel (Recommended)

BuildModel introduces mutations and calculates ΔΔG in one step:

```bash
# Create mutation file
# Format: {CHAIN}{WT_AA}{POSITION}{MUT_AA};
echo "AK135R;" > individual_list.txt

# Run BuildModel
$FOLDX_BIN --command=BuildModel \
           --pdb=structure_Repair.pdb \
           --mutant-file=individual_list.txt \
           --numberOfRuns=10 \
           --output-dir=results/
```

**Key Parameters:**

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--numberOfRuns` | 1 | Number of independent runs |
| `--output-dir` | . | Output directory |
| `--pdb-dir` | . | Input PDB directory |
| `--clean-mode` | 0 | Clean up level (0-3) |

### PositionScan

Scan all possible mutations at a position:

```bash
# Create position file
echo "A135a" > positions.txt  # 'a' = all amino acids

$FOLDX_BIN --command=PositionScan \
           --pdb=structure_Repair.pdb \
           --positions=positions.txt \
           --output-dir=results/
```

### Stability

Calculate absolute stability (ΔG) of a structure:

```bash
$FOLDX_BIN --command=Stability \
           --pdb=structure.pdb \
           --output-dir=results/
```

### AnalyseComplex (for protein-protein interfaces)

```bash
$FOLDX_BIN --command=AnalyseComplex \
           --pdb=complex.pdb \
           --analyseComplexChains=A,B \
           --output-dir=results/
```

---

## Running the Analysis

### Single Variant Analysis

```bash
#!/bin/bash
# run_single_variant.sh

STRUCTURE=$1    # e.g., structure_Repair.pdb
CHAIN=$2        # e.g., A
VARIANT=$3      # e.g., K135R
REPLICATES=${4:-10}

# Parse variant
WT_AA=${VARIANT:0:1}
POSITION=${VARIANT:1:-1}
MUT_AA=${VARIANT: -1}

# Create output directory
OUTPUT_DIR="results/${VARIANT}"
mkdir -p "$OUTPUT_DIR"

# Create mutation file
echo "${CHAIN}${WT_AA}${POSITION}${MUT_AA};" > "$OUTPUT_DIR/individual_list.txt"

# Run FoldX
$FOLDX_BIN --command=BuildModel \
           --pdb="$STRUCTURE" \
           --mutant-file="$OUTPUT_DIR/individual_list.txt" \
           --numberOfRuns=$REPLICATES \
           --output-dir="$OUTPUT_DIR" \
           > "$OUTPUT_DIR/foldx.log" 2>&1

# Check success
if [ -f "$OUTPUT_DIR/Dif_${STRUCTURE%.pdb}.fxout" ]; then
    echo "✓ $VARIANT completed successfully"
else
    echo "✗ $VARIANT failed - check $OUTPUT_DIR/foldx.log"
fi
```

### Batch Processing

```bash
#!/bin/bash
# run_batch.sh

STRUCTURE=$1
VARIANT_FILE=$2
REPLICATES=${3:-10}

# Read variants from file (one per line: K135R, A112V, etc.)
while IFS= read -r variant; do
    # Skip empty lines and comments
    [[ -z "$variant" || "$variant" == \#* ]] && continue

    echo "Processing: $variant"
    ./run_single_variant.sh "$STRUCTURE" A "$variant" $REPLICATES

done < "$VARIANT_FILE"

echo "Batch processing complete!"
```

### Parallel Processing

```bash
#!/bin/bash
# run_parallel.sh

STRUCTURE=$1
VARIANT_FILE=$2
MAX_JOBS=${3:-4}

# Use GNU parallel or xargs for parallelization
cat "$VARIANT_FILE" | grep -v '^#' | grep -v '^$' | \
    xargs -P $MAX_JOBS -I {} ./run_single_variant.sh "$STRUCTURE" A {}

echo "Parallel processing complete!"
```

---

## Output Files

### BuildModel Outputs

| File | Description |
|------|-------------|
| `Dif_*.fxout` | ΔΔG values (this is what you need) |
| `Average_*.fxout` | Averaged energies |
| `Raw_*.fxout` | Individual run raw data |
| `PdbList_*.fxout` | List of generated PDBs |
| `*_1.pdb` ... `*_N.pdb` | Mutant structure models |
| `WT_*.pdb` | Repaired wildtype structures |

### Parsing Dif Files

```python
import os
import numpy as np
import pandas as pd

def parse_dif_file(filepath):
    """
    Parse FoldX Dif_*.fxout file to extract ΔΔG values.

    Returns:
        dict with variant name, ΔΔG statistics
    """
    ddg_values = []

    with open(filepath, 'r') as f:
        for line in f:
            # Skip header
            if line.startswith('Pdb') or line.strip() == '':
                continue

            parts = line.split('\t')
            if len(parts) >= 2:
                try:
                    # Column 2 is total ΔΔG
                    ddg = float(parts[1])
                    ddg_values.append(ddg)
                except (ValueError, IndexError):
                    continue

    if not ddg_values:
        return None

    return {
        'n_replicates': len(ddg_values),
        'ddg_mean': np.mean(ddg_values),
        'ddg_median': np.median(ddg_values),
        'ddg_std': np.std(ddg_values, ddof=1),
        'ddg_iqr': np.percentile(ddg_values, 75) - np.percentile(ddg_values, 25),
        'ddg_min': np.min(ddg_values),
        'ddg_max': np.max(ddg_values),
        'raw_values': ddg_values
    }
```

### Aggregating Results

```python
def aggregate_results(results_dir, output_file):
    """
    Aggregate all FoldX results into a single CSV file.
    """
    results = []

    for variant_dir in os.listdir(results_dir):
        variant_path = os.path.join(results_dir, variant_dir)

        if not os.path.isdir(variant_path):
            continue

        # Find Dif file
        dif_files = [f for f in os.listdir(variant_path)
                     if f.startswith('Dif_') and f.endswith('.fxout')]

        if not dif_files:
            print(f"Warning: No Dif file for {variant_dir}")
            continue

        dif_path = os.path.join(variant_path, dif_files[0])
        stats = parse_dif_file(dif_path)

        if stats:
            stats['variant'] = variant_dir
            results.append(stats)

    df = pd.DataFrame(results)
    df = df[['variant', 'n_replicates', 'ddg_mean', 'ddg_median',
             'ddg_std', 'ddg_iqr', 'ddg_min', 'ddg_max']]

    df.to_csv(output_file, index=False)
    print(f"Saved {len(df)} variants to {output_file}")

    return df
```

---

## Statistical Analysis

### Recommended Statistics

**For FoldX (which uses stochastic rotamer sampling):**

| Metric | Formula | When to Use |
|--------|---------|-------------|
| **Median** | 50th percentile | Primary metric (robust) |
| **IQR** | Q75 - Q25 | Variability measure |
| **Mean ± SD** | μ ± σ | If normally distributed |
| **95% CI** | Mean ± 1.96*SEM | Publication reporting |

### Quality Control Checks

```python
def quality_control(df):
    """
    Perform quality control on FoldX results.
    """
    issues = []

    # 1. Check replicate count
    low_reps = df[df['n_replicates'] < 5]
    if len(low_reps) > 0:
        issues.append(f"⚠️ {len(low_reps)} variants with <5 replicates")

    # 2. Check high variance
    high_var = df[df['ddg_iqr'] > 3.0]
    if len(high_var) > 0:
        issues.append(f"⚠️ {len(high_var)} variants with IQR > 3.0 kcal/mol")
        for _, row in high_var.iterrows():
            print(f"   - {row['variant']}: IQR = {row['ddg_iqr']:.2f}")

    # 3. Check extreme values
    extreme = df[(df['ddg_median'] > 15) | (df['ddg_median'] < -15)]
    if len(extreme) > 0:
        issues.append(f"⚠️ {len(extreme)} variants with extreme ΔΔG (>15 kcal/mol)")

    # Summary
    if not issues:
        print("✓ All quality checks passed")
    else:
        print("Quality Control Issues:")
        for issue in issues:
            print(f"  {issue}")

    return issues
```

### Group Comparison

```python
from scipy import stats

def compare_groups(df, group_col='classification'):
    """
    Compare ΔΔG between pathogenic and benign variants.
    """
    pathogenic = df[df[group_col] == 'pathogenic']['ddg_median']
    benign = df[df[group_col] == 'benign']['ddg_median']

    # Mann-Whitney U test
    statistic, pvalue = stats.mannwhitneyu(pathogenic, benign,
                                            alternative='greater')

    # Effect size (rank-biserial correlation)
    n1, n2 = len(pathogenic), len(benign)
    effect_size = 1 - (2 * statistic) / (n1 * n2)

    print(f"Pathogenic (n={n1}): {pathogenic.median():.2f} ± {pathogenic.std():.2f} kcal/mol")
    print(f"Benign (n={n2}): {benign.median():.2f} ± {benign.std():.2f} kcal/mol")
    print(f"Mann-Whitney U test: p = {pvalue:.2e}")
    print(f"Effect size (r): {effect_size:.3f}")

    return {'statistic': statistic, 'pvalue': pvalue, 'effect_size': effect_size}
```

---

## Advanced Topics

### Using Structural Ensembles

For improved robustness, analyze multiple conformations:

```bash
# Run for multiple conformations
for seed in seed1 seed2 seed3; do
    ./run_single_variant.sh "structure_${seed}_Repair.pdb" A K135R 10
    mv results/K135R "results/K135R_${seed}"
done

# Aggregate across seeds
python aggregate_seeds.py results/K135R_seed* --output results/K135R_aggregated.csv
```

### Analyzing Protein Complexes

```bash
# For protein-protein interface mutations
$FOLDX_BIN --command=BuildModel \
           --pdb=complex_Repair.pdb \
           --mutant-file=individual_list.txt \
           --numberOfRuns=10

# Analyze interface effects
$FOLDX_BIN --command=AnalyseComplex \
           --pdb=complex_K135R_1.pdb \
           --analyseComplexChains=A,B
```

### Custom Rotamer Library

For non-standard conditions or modified residues:

```bash
# Use custom rotabase
$FOLDX_BIN --command=BuildModel \
           --pdb=structure_Repair.pdb \
           --mutant-file=individual_list.txt \
           --rotabaseLocation=/path/to/rotabase.txt
```

---

## Publication Methods Template

### Short Version (Abstract/Brief Methods)

> Protein stability effects were calculated using FoldX 5.0 (Delgado et al., 2019). Structures were optimized using RepairPDB, and ΔΔG values were calculated using BuildModel with 10 independent replicates per variant. ΔΔG > 1.0 kcal/mol was considered destabilizing.

### Full Version (Detailed Methods)

> **Protein Stability Prediction**
>
> Protein stability changes upon mutation (ΔΔG) were calculated using FoldX version 5.0 (Delgado et al., 2019). Input structures were prepared using the RepairPDB command to optimize hydrogen bonding networks and resolve steric clashes. For each variant, the BuildModel command was executed with 10 independent replicates to account for rotamer sampling variability. The mutation file format followed FoldX conventions ({chain}{wildtype}{position}{mutant};). ΔΔG values were calculated as the difference between mutant and wildtype total energies (ΔΔG = ΔG_mut - ΔG_wt). Results are reported as median ± interquartile range (IQR) across replicates. Variants with ΔΔG > 1.0 kcal/mol were classified as destabilizing, those with ΔΔG < -1.0 kcal/mol as stabilizing, and intermediate values as neutral. Statistical comparisons between variant groups were performed using the Mann-Whitney U test with significance threshold p < 0.05.
>
> **References:**
> Delgado J, et al. FoldX 5.0: working with RNA, small molecules and a new graphical interface. Bioinformatics. 2019;35(20):4168-4169.

---

## References

1. **FoldX 5.0:**
   Delgado J, Radusky LG, Cianferoni D, Serrano L. FoldX 5.0: working with RNA, small molecules and a new graphical interface. *Bioinformatics*. 2019;35(20):4168-4169.

2. **Original FoldX Method:**
   Schymkowitz J, Borg J, Stricher F, Nys R, Rousseau F, Serrano L. The FoldX web server: an online force field. *Nucleic Acids Res*. 2005;33(Web Server issue):W382-8.

3. **Validation Studies:**
   Guerois R, Nielsen JE, Serrano L. Predicting changes in the stability of proteins and protein complexes: a study of more than 1000 mutations. *J Mol Biol*. 2002;320(2):369-87.

4. **Best Practices:**
   Buß O, Rudat J, Zelena K. FoldX as Protein Engineering Tool: Better Than Random Based Approaches? *Comput Struct Biotechnol J*. 2018;16:25-33.
