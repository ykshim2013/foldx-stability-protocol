---
name: foldx-analysis
description: FoldX protein stability analysis with RepairPDB structure preparation and BuildModel ΔΔG calculations. Use when running FoldX stability predictions on AlphaFold or experimental PDB structures for missense variant pathogenicity analysis.
---

# FoldX Protein Stability Analysis

## Overview

A workflow for FoldX (5.1) stability analysis: RepairPDB → wild-type-checked
mutation files → BuildModel (5 runs) → ΔΔG parsing. FoldX estimates the
free-energy change on mutation (ΔΔG, kcal/mol) with an empirical force field.

**Validation status**: the parser and wild-type check are covered by unit tests. Accuracy
against experimental ΔΔG has **not** been benchmarked (see "Validation" below).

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
- NMR or crystal constructs carry tags (e.g. an N-terminal GSSGSSG cloning tag shifts every
  position by a constant offset relative to UniProt).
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
- Format written: `<WT><chain><pos><MUT>;` (e.g. `KA135R;`), one file per variant.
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
- Runtime scales with structure size. One measurement: about 9 s per variant (5 runs,
  ~2,000-residue model, 3 workers, FoldX 5.1 on macOS).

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
- If a ΔΔG cut-off is used, take it from the literature and cite it. A small or negative
  ΔΔG is not evidence of benignity. Stability predictors are inferior to the best variant
  effect predictors for identifying pathogenic variants, and their usefulness differs between
  proteins, largely because many pathogenic variants act through mechanisms other than
  destabilization (Gerasimavicius 2020).
- ΔΔG reflects folding stability only. It does not capture loss of DNA binding,
  protein–protein interfaces, or gain of function. It is unreliable in disordered or
  low-pLDDT regions. Combine it with other evidence and do not use it alone for ACMG.

## Validation

```bash
python3 -m unittest discover -s tests -v      # 19 tests; FoldX not needed
```
The tests use synthetic files in the exact FoldX 5.1 layout (`tests/synthetic_fxout.py`; the
numbers are test inputs, not predictions). They cover: banner handling, ΔΔG = mean over runs
(not run 1), population vs sample SD, multiple mutation sets per directory, the
Average-vs-Dif consistency check, the wild-type check and generator exclusions, and the FoldX
lookup order.

To check the parser against results you already trust, for example after a FoldX update:
```bash
python3 tests/regression_full.py --results-dir RESULTS/ --reference reference.tsv
```
The reference TSV format is described at the top of `regression_full.py`.

**Before using a new FoldX binary** (licence renewal or new build): record its checksum
(`shasum -a 256 $FOLDX`), rerun a few variants you have run before, and confirm the per-run
values are unchanged. FoldX does not print its licence expiry date. When it expires, it prints
"Your foldX time has expired on …".

**Not validated**: accuracy against experimental ΔΔG. Benchmark on a published set (e.g. S669;
Pancotti 2022) and report Pearson r and RMSE before citing performance.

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
- `references/foldx_file_formats.md`: input and output file formats (FoldX 5.1)
- `tests/`: unit tests, synthetic FoldX-format file generator, regression script
- `local/` (optional, user-created): site-specific validation records and real-data tests.
  These are not part of the published protocol, so keep them out of any public copy.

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
- Gerasimavicius L, Liu X, Marsh JA. Identification of pathogenic missense mutations using protein stability predictors. *Sci Rep.* 2020;10:15387. doi:10.1038/s41598-020-72404-w
- Pancotti C, et al. Predicting protein stability changes upon single-point mutation: a thorough comparison of the available tools on a new dataset. *Brief Bioinform.* 2022;23(2):bbab555. doi:10.1093/bib/bbab555
