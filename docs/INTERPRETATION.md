# Interpreting FoldX ΔΔG Results

This guide explains how to interpret ΔΔG values from FoldX stability analysis.

> **v2 note (2026-12-13).** This is v1 guidance. The ΔΔG cut-offs below are conventions, not
> calibrated decision rules. The earlier ΔΔG→ACMG table has been removed (see *Clinical
> Interpretation*). For the validated pipeline and its interpretation guidance, see
> [`skill/foldx-analysis/SKILL.md`](../skill/foldx-analysis/SKILL.md).

---

## Understanding ΔΔG

### Basic Definition

**ΔΔG = ΔG_mutant - ΔG_wildtype**

Where:
- **ΔG** = Gibbs free energy of protein folding
- Units: **kcal/mol** (1 kcal/mol ≈ 4.184 kJ/mol)

### Interpretation

| ΔΔG Value | Effect on Stability | Biological Interpretation |
|-----------|---------------------|---------------------------|
| > 0 | Destabilizing | Mutation reduces protein stability |
| = 0 | Neutral | No change in stability |
| < 0 | Stabilizing | Mutation increases protein stability |

---

## Classification Thresholds

### Conservative Thresholds (Recommended)

| ΔΔG Range (kcal/mol) | Classification | Confidence |
|----------------------|----------------|------------|
| > 2.0 | Highly destabilizing | High |
| 1.0 to 2.0 | Moderately destabilizing | Moderate |
| -1.0 to 1.0 | Neutral | Moderate |
| -2.0 to -1.0 | Moderately stabilizing | Moderate |
| < -2.0 | Highly stabilizing | High |

### Why These Thresholds?

- **FoldX accuracy:** ~0.8 kcal/mol RMSE vs experimental
- **Thermal energy:** RT ≈ 0.6 kcal/mol at 298K
- **±1.0 kcal/mol:** Captures noise in predictions
- **±2.0 kcal/mol:** High-confidence classification

### Comparison with Literature

| Source | Destabilizing | Neutral | Stabilizing |
|--------|---------------|---------|-------------|
| This protocol | > 1.0 | -1.0 to 1.0 | < -1.0 |
| Guerois et al. (2002) | > 0.5 | -0.5 to 0.5 | < -0.5 |
| Schymkowitz et al. (2005) | > 1.0 | -1.0 to 1.0 | < -1.0 |
| Tokuriki & Tawfik (2009) | > 1.0 | -0.5 to 1.0 | < -0.5 |

---

## Clinical Interpretation

### Pathogenicity Prediction

For **clinical variant interpretation** (ACMG/AMP):

ClinGen's calibration of computational evidence for PP3/BP4 derived score intervals for thirteen
missense variant interpretation tools (Pejaver et al. 2022). No such calibrated interval exists for
FoldX ΔΔG, so this guide does not map ΔΔG values to PP3 or BP4. A stabilizing or near-zero ΔΔG
is not evidence of benignity: many pathogenic variants act through mechanisms other than
destabilization (Gerasimavicius et al. 2020). Use a calibrated predictor for PP3/BP4. ΔΔG can
inform a mechanistic hypothesis.

- Pejaver V, Byrne AB, Feng BJ, et al. Calibration of computational tools for missense variant
  pathogenicity classification and ClinGen recommendations for PP3/BP4 criteria.
  *Am J Hum Genet*. 2022;109(12):2163-2177. doi:10.1016/j.ajhg.2022.10.013
- Gerasimavicius L, Liu X, Marsh JA. Identification of pathogenic missense mutations using protein
  stability predictors. *Sci Rep*. 2020;10:15387. doi:10.1038/s41598-020-72404-w

### Important Caveats

1. **Computational evidence is supporting, not standalone**
   - Always combine with other evidence types
   - Clinical significance requires multiple lines of evidence

2. **FoldX limitations:**
   - Does not capture all functional effects
   - May miss long-range conformational changes
   - Interface effects may differ from folding effects

3. **Context matters:**
   - Buried residues: stability predictions more reliable
   - Surface residues: may affect function without destabilizing
   - Interface residues: consider binding effects separately

---

## Statistical Reporting

### What to Report

**For individual variants:**
```
K135R: ΔΔG = 2.34 ± 0.45 kcal/mol (mean ± SD, n=10)
       Median = 2.28 kcal/mol, IQR = 0.62
       Classification: Destabilizing
```

**For group comparisons** (format example only; the numbers are invented and are not results):
```
Pathogenic (n=24): median ΔΔG = 3.45 kcal/mol (IQR: 1.8-5.2)
Benign (n=16): median ΔΔG = 0.12 kcal/mol (IQR: -0.5-0.8)
Mann-Whitney U test: p < 0.001
ROC AUC: 0.89
```

### Preferred Statistics

| Metric | When to Use | Advantage |
|--------|-------------|-----------|
| **Median** | Primary reporting | Robust to outliers |
| **IQR** | Variability | Robust to outliers |
| **Mean ± SD** | Normal distribution | Familiar metric |
| **95% CI** | Publications | Clear uncertainty |

---

## Quality Flags

### When Results May Be Unreliable

⚠️ **High variance (IQR > 3.0 kcal/mol)**
- Indicates poor convergence
- Consider increasing replicates
- May need structural ensemble

⚠️ **Low replicate count (n < 5)**
- Insufficient sampling
- Statistics unreliable
- Run more replicates

⚠️ **Extreme values (|ΔΔG| > 10 kcal/mol)**
- May indicate modeling artifact
- Visually inspect structure
- Report as "highly destabilizing" without exact value

⚠️ **Inconsistent across seeds**
- High CV (>100%) across conformations
- Structure-dependent prediction
- Report average with large uncertainty

---

## Energy Components

### Decomposing ΔΔG

FoldX reports individual energy terms:

| Term | Favorable When | Indicates |
|------|----------------|-----------|
| `backbone_hbond` | More negative | Better backbone H-bonds |
| `sidechain_hbond` | More negative | Better sidechain H-bonds |
| `van_der_waals` | More negative | Better packing |
| `electrostatics` | More negative | Favorable charge interactions |
| `solvation_polar` | More negative | Favorable polar solvation |
| `solvation_hydrophobic` | More negative | Favorable hydrophobic burial |
| `entropy_sidechain` | Less negative | Less conformational restriction |

### Using Components for Mechanism

```
K135R ΔΔG breakdown:
  van_der_waals:      +0.8 kcal/mol (larger sidechain, clashes)
  sidechain_hbond:    -0.3 kcal/mol (new H-bond)
  electrostatics:     +0.5 kcal/mol (charge introduction)
  solvation_polar:    +1.2 kcal/mol (desolvation penalty)
  ---
  Total:              +2.2 kcal/mol (destabilizing)

Mechanism: Buried charge introduction with desolvation penalty
           partially compensated by new hydrogen bond
```

---

## Comparison with Other Methods

### Expected Correlations

| Method | Correlation with FoldX | Notes |
|--------|------------------------|-------|
| Rosetta cartesian_ddG | r ≈ 0.6-0.8 | Similar physics-based |
| SDM/mCSM | r ≈ 0.5-0.7 | ML-based, different features |
| Experimental ΔΔG | r ≈ 0.7-0.8 | Gold standard |

### When Methods Disagree

1. **FoldX predicts destabilizing, Rosetta predicts neutral:**
   - Check sidechain conformations
   - Different rotamer sampling
   - Consider both predictions

2. **All methods predict neutral, but variant is pathogenic:**
   - May affect function without destabilizing
   - Consider interface/binding effects
   - Check catalytic residues

3. **Predictions correlate but absolute values differ:**
   - Focus on relative ranking
   - Use threshold based on your dataset

---

## Visualization

### Recommended Plots

1. **Boxplot by classification**
   - Shows separation between groups
   - Highlights outliers

2. **ROC curve**
   - Evaluates discrimination ability
   - Identifies optimal threshold

3. **ΔΔG distribution histogram**
   - Shows overall value spread
   - Identifies bimodal distributions

4. **FoldX vs Rosetta scatter**
   - Shows method agreement
   - Identifies discordant variants

---

## References

1. Guerois R, et al. (2002). Predicting changes in the stability of proteins and protein complexes. J Mol Biol. 320:369-387.

2. Schymkowitz J, et al. (2005). The FoldX web server. Nucleic Acids Res. 33:W382-388.

3. Tokuriki N, Tawfik DS. (2009). Stability effects of mutations and protein evolvability. Curr Opin Struct Biol. 19:596-604.

4. Iqbal S, et al. (2021). Comprehensive analysis of missense variants. NAR Genomics Bioinformatics. 3:lqab011.
