---
name: foldx-analysis
description: FoldX protein stability analysis with RepairPDB structure preparation and BuildModel ΔΔG calculations. Use when running FoldX stability predictions on AlphaFold or experimental PDB structures for missense variant pathogenicity analysis.
---

# FoldX Protein Stability Analysis

## Overview

A workflow for FoldX (5.1) stability analysis: RepairPDB → wild-type-checked
mutation files → BuildModel (5 runs) → ΔΔG parsing. FoldX estimates the
free-energy change on mutation (ΔΔG, kcal/mol) with an empirical force field.

**Validation status (2026-12-11)**: parser regression and end-to-end runs passed.
Accuracy against experimental ΔΔG has **not** been benchmarked yet (see
"Validation" below).

## Workflow Decision Tree

```
Have structure + variant list?
├─ YES
│  ├─ Structure already *_Repair.pdb? → YES: Step 2 | NO: Step 1
│  └─ Variant positions in the STRUCTURE's numbering? → if not, renumber first (Step 0)
└─ NO → ask for the PDB path and a variant CSV (wt_aa, position, mut_aa[, chain])
```

## Step 0: Residue numbering (do not skip)

FoldX mutation codes use the residue numbers **in the PDB file**, which often
differ from UniProt or HGVS numbering:
- NMR or crystal constructs carry tags. Example: ZFHX3 2DA1 residue 8 = UniProt 2146
  (offset +2138; 7-residue GSSGSSG cloning tag). This was checked: 57/57 identical.
- AlphaFold fragments and isoform-specific models restart or shift numbering.

Use the PDB `DBREF`/`SEQADV` records to convert positions. The WT check in Steps 2–3
then catches any conversion error.

## Step 1: RepairPDB

```bash
python scripts/run_foldx_repairpdb.py --input model.pdb [--output model_Repair.pdb]
```
Runs `foldx --command=RepairPDB --pdb=<file>`. Output: `<stem>_Repair.pdb`.
For multi-model NMR files, extract one model first; FoldX residue reading uses
the first model.

## Step 2: Generate mutation files (with WT check)

```bash
python scripts/generate_foldx_mutations.py \
    --variants variants.csv --output mutation_files/ --pdb model_Repair.pdb [--strict]
```
- Format written: `<WT><chain><pos><MUT>;` (e.g. `GA177A;`), one file per variant.
- With `--pdb`, each variant's `wt_aa` is compared with the structure. Variants with
  a WT mismatch, a residue absent from the structure, an invalid amino-acid code, or wt == mut
  are **excluded** and listed in `wt_check_report.csv`. `--strict` exits with code 2 instead.

## Step 3: BuildModel

```bash
python scripts/run_foldx_buildmodel.py \
    --structure model_Repair.pdb --mutation-dir mutation_files/ --output results/ --workers 8
```
- Runs `foldx --command=BuildModel --pdb=... --mutant-file=individual_list.txt --numberOfRuns=5`.
  **The FoldX 5.1 default for numberOfRuns is 1**; the script sets 5 explicitly.
- Every mutation is WT-checked again against the structure. Mismatches are recorded as
  `wt_mismatch` and not run (`--skip-wt-check` disables this).
- Each `work_mutation_*` directory gets `foldx_output.log`, which holds the command,
  stdout and stderr. The exit code is recorded in `buildmodel_results.csv`.
- Measured runtime: 9.1 s per variant (5 runs, 2,009-residue SCN1A model, 3 workers,
  this Mac, FoldX 5.1). It scales with structure size.

## Step 4: Parse results

```bash
python scripts/parse_foldx_results.py --foldx-dir results/ --output ddg.csv
# results from another layout, e.g. one directory per variant:
python scripts/parse_foldx_results.py --foldx-dir old_run/ --dir-glob '*' --output ddg.csv
```

| Column | Meaning |
|---|---|
| `ddg` | **Mean ΔΔG over runs** (kcal/mol), `total energy` in `Average_*.fxout` |
| `sd_foldx` | FoldX `SD` = **population** SD (n) of per-run values |
| `sd_sample` | sample SD (n−1) of per-run values from `Dif_*.fxout` |
| `n_runs`, `ddg_median`, `ddg_min`, `ddg_max`, `abs_ddg` | per-run statistics |
| `ddg_runs_mean` | mean recomputed from `Dif`; must match `ddg` within 1e-3, otherwise status = `inconsistent` |
| `avg_<term>` | energy-term breakdown (van der Waals, solvation, …) |
| `status` | `success` / `failed` (no output; see `foldx_output.log`) / `parse_error` / `inconsistent` |

Every `.fxout` file has an 8-line banner before the `Pdb` header;
`foldx_io.read_fxout` handles this. See `references/foldx_file_formats.md`.

## Interpretation

- **No labels are applied by the code.** Report ΔΔG with its SD (say whether it is
  population or sample SD) and the number of runs.
- If a ΔΔG cut-off is used, take it from the literature and cite it. Do not
  treat negative ΔΔG (stabilising) as evidence of benignity. Stabilising variants can
  also be pathogenic (Gerasimavicius 2020).
- ΔΔG reflects folding stability only. It does not capture loss of DNA binding,
  protein–protein interfaces, or gain of function. It is unreliable in disordered or
  low-pLDDT regions. Combine it with other evidence and do not use it alone for ACMG.

## Validation

Run the tests: `python3 -m unittest discover -s tests -v` (no FoldX needed).
Full regression: `python3 tests/regression_full.py`.

Results recorded 2026-12-11 (FoldX 5.1, macOS):
1. **Unit tests**: 16/16 pass. They cover the banner header, mean (not run 1), population vs
   sample SD, multi-mutation sets, the consistency check, the WT check, and generator exclusion.
2. **Parser regression**: 247 SCN1A 5-run results compared with a separately written
   parser. 241/241 agree within rounding (max |Δ mean| 0.0005, max |Δ SD| 0.0005,
   r = 1.000000). The 6 FoldX failures are identical in both parsers. One reference-side
   anomaly (M145T median) is documented in `regression_full.py`.
3. **WT check**: on the SCN1A set it flagged exactly the 6 variants FoldX had
   rejected with "Specified residue not found" (6/6). It flagged none of the 241 successful runs.
4. **End-to-end with FoldX**: generate → BuildModel → parse for G177A and A104V
   reproduced the stored per-run ΔΔG values exactly (max |diff| = 0). A deliberate
   mismatch (E1923R; structure has Q) was blocked before FoldX ran.
5. **RepairPDB**: ran on ZFHX3 2DA1 model 1 (70 residues) in 35 s.
6. **Reuse on a new protein** (2026-12-13): a clean copy of the skill was run from an unrelated
   directory, using `$FOLDX` to point at a separate copy of the binary, on ZFHX3 homeodomain 1
   (PDB 2DA1 model 1). RepairPDB → generate → BuildModel (5 runs) → parse completed for
   4/4 test substitutions. A wrong-WT entry (R54A; structure has W) was excluded. Repeating
   RepairPDB gave ATOM records identical to the 2026-12-11 run.

### FoldX binary log
After each licence renewal or binary change, rerun the unit tests, the full regression, and the
end-to-end check (G177A, A104D, A104V vs stored SCN1A values). Then add a row here.

| Date | Binary (SHA-256, first 16) | Result |
|---|---|---|
| 2026-12-13 | `3d2a9e588dd138f7` (FoldX 5.1, file dated 2026-01-12, academic licence renewed by user) | Unit 16/16, regression PASS, end-to-end G177A/A104D/A104V max \|diff\| = 0 (15/15 runs); E1923R blocked; no expiry message |

Check the current binary: `shasum -a 256 /Applications/YASARA.app/Contents/yasara/plg/foldx`.
The binary does not print its expiry date. When it expires, FoldX prints "Your foldX time has expired on …".

**Not yet validated**: accuracy against experimental ΔΔG. The next step is to benchmark on S669
(Pancotti 2022) and report Pearson r and RMSE before citing performance.

## FoldX Installation

```bash
export FOLDX="/Applications/YASARA.app/Contents/yasara/plg/foldx"   # macOS (YASARA plugin)
$FOLDX --help | head            # should print the FoldX 5.1 banner
```
The scripts find FoldX in this order: `--foldx PATH`, then `$FOLDX`, then `foldx`/`foldx5`
on `PATH`, then the YASARA plugin and `/usr/local/bin`. If `--foldx` or `$FOLDX` names a
missing file, the scripts stop with an error instead of falling back to another binary.
The scripts print the binary they used, and BuildModel also records it in each `foldx_output.log`.
FoldX academic licences are time-limited. If the binary stops running, renew it at
https://foldxsuite.crg.eu/.

## Resources

- `scripts/foldx_io.py`: `.fxout` reader, PDB residue map, mutation-code parser, WT check
- `scripts/run_foldx_repairpdb.py`, `scripts/generate_foldx_mutations.py`,
  `scripts/run_foldx_buildmodel.py`, `scripts/parse_foldx_results.py`
- `references/foldx_parameters.md`: flags and defaults checked against `foldx --help`
- `references/foldx_commands.md`: command overview
- `references/foldx_file_formats.md`: input and output formats taken from real output
- `tests/`: unit tests, fixtures (3 real SCN1A outputs), full regression script

## Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `wt_mismatch` / excluded in `wt_check_report.csv` | Position not in the structure's numbering (Step 0) or wrong chain |
| `failed` with "Specified residue not found" in `foldx_output.log` | Same as above (only possible with `--skip-wt-check`) |
| `parse_error` | `.fxout` lacks a `Pdb` header line; look at the file |
| `inconsistent` | `Average` mean ≠ `Dif` mean; check for truncated or overwritten output |
| FoldX not found | Set `FOLDX` or pass `--foldx` |

## References

- Guerois R, Nielsen JE, Serrano L. Predicting changes in the stability of proteins and protein complexes: a study of more than 1000 mutations. *J Mol Biol.* 2002;320:369-387. doi:10.1016/S0022-2836(02)00442-4
- Schymkowitz J, et al. The FoldX web server: an online force field. *Nucleic Acids Res.* 2005;33:W382-W388. doi:10.1093/nar/gki387
- Delgado J, et al. FoldX 5.0: working with RNA, small molecules and a new graphical interface. *Bioinformatics.* 2019;35:4168-4169. doi:10.1093/bioinformatics/btz184
- Gerasimavicius L, Liu X, Marsh JA. Identification of pathogenic missense mutations using protein stability predictors. *Sci Rep.* 2020;10:15387. PMID 32958805
- Pancotti C, et al. Predicting protein stability changes upon single-point mutation: a thorough comparison of the available tools on a new dataset. *Brief Bioinform.* 2022;23(2):bbab555. PMID 35021190
