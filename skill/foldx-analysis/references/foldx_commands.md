# FoldX Command Reference

Official FoldX Suite commands for protein stability analysis.

## RepairPDB

Optimize protein structure for FoldX force field.

**Command**:
```bash
foldx --command=RepairPDB --pdb=<structure.pdb>
```

**Output**:
- `<structure>_Repair.pdb`: Optimized structure

**When to use**:
- ALWAYS before BuildModel
- With AlphaFold structures (required)
- With experimental PDB structures (recommended)

## BuildModel

Calculate ΔΔG for point mutations.

**Command**:
```bash
foldx --command=BuildModel \
      --pdb=<structure_Repair.pdb> \
      --mutant-file=<mutation_file.txt> \
      --numberOfRuns=5
```

**Parameters**:
- `--pdb`: Repaired PDB structure (from RepairPDB)
- `--mutant-file`: Mutation list file (individual_list.txt format)
- `--numberOfRuns`: Number of runs (FoldX 5.1 default: **1**; this skill uses 5)

**Output Files**:
- `Dif_<pdb>_Repair.fxout`: per-run ΔΔG (one row per run)
- `Average_<pdb>_Repair.fxout`: mean ΔΔG and population SD across runs
- `Raw_<pdb>_Repair.fxout`: absolute energies of WT and mutant models per run
- `PdbList_<pdb>_Repair.fxout`: List of generated structures

## PositionScan

Scans substitutions at given positions. The `--positions` syntax is not listed in
FoldX 5.1 `--help` and has not been tested with this skill. Check it in the
official FoldX documentation before use.

## Stability

Calculate total protein stability.

**Command**:
```bash
foldx --command=Stability --pdb=<structure.pdb>
```

**Output**:
- Total energy (kcal/mol)

## AlaScan

Alanine scanning mutagenesis.

**Command**:
```bash
foldx --command=AlaScan --pdb=<structure_Repair.pdb>
```

**Output**:
- ΔΔG for all mutations to Alanine

## Common Parameters

See `foldx_parameters.md` for flags and defaults checked against FoldX 5.1
`--help`. Notable points: `--numberOfRuns` defaults to 1, `--water` defaults to `-IGNORE` and its values
include the dash, `--vdwDesign` defaults to 2, and use `--out-pdb` (not `--pdb-out`).

## Mutation File Formats

### Individual List (single mutations)

Format: `<WT_AA><Chain><Position><Mut_AA>;`

Example:
```
RA45Q;
```

### Multiple Mutations (one file)

Format: One mutation per line

Example:
```
RA45Q;
RA46K;
RA47E;
```

### Combined Mutations (multiple mutations applied together)

Format: Comma-separated

Example:
```
RA45Q,RA46K;
```

## Output File Formats

See `foldx_file_formats.md` (written from real FoldX 5.1 output). In short: each
`.fxout` file has an 8-line banner before the `Pdb` header. `Dif` holds per-run
`total energy` with no SD column. `Average` holds the mean `total energy` plus `SD`
(population).

## Troubleshooting

FoldX error wording varies between builds, so check `foldx_output.log` in each
work directory (written by `run_foldx_buildmodel.py`). Common causes:
- wrong residue numbering (use the structure's numbering; the WT check catches this)
- no `*_Repair.pdb` (run RepairPDB first)
- an expired FoldX licence (if `foldx --version` fails, renew the licence)

## Best Practices

1. **Always run RepairPDB first** before BuildModel
2. Use **5-10 runs** for averaging (`--numberOfRuns=5`)
3. Report the SD across runs (state whether population or sample SD)
4. Use **repaired structures** (`*_Repair.pdb`) for all calculations
5. Validate results with **multiple predictors** (Rosetta, AlphaMissense)

## References

- FoldX Suite: http://foldxsuite.crg.eu/
- Schymkowitz et al. (2005). "The FoldX web server" NAR 33: W382-388
- Guerois et al. (2002). "Predicting changes in the stability of proteins" JMB 320: 369-387
