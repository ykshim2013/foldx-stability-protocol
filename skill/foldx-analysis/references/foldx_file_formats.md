# FoldX 5.1 File Formats (taken from real output)

Examples come from `SCN1A/foldx_analysis/foldx_results_5runs/G177A` (FoldX 5.1,
5 runs, mutation `GA177A;`).

## individual_list.txt (input)

One line per mutation set; codes in a set are comma-separated; each line ends with `;`.
Code = `<WT><chain><position><mutant>`; position uses the **structure's** numbering.

```
GA177A;
RA45Q,RA46K;      <- two substitutions modelled together as one set
```

## Banner (shared by every .fxout file)

Every table starts with 8 banner lines, then the header line that begins with `Pdb\t`:

```
FoldX 5.1 (2011)
by the FoldX Consortium
Jesper Borg, Frederic Rousseau, Joost Schymkowitz,
Luis Serrano and Francois Stricher
------------------------------------------------------

PDB file analysed: batch
Output type: BuildModel
Pdb	total energy	Backbone Hbond	...
```

Parse by finding the `Pdb\t` line (`foldx_io.read_fxout`). Reading with
`pd.read_csv(sep='\t')` from line 1 fails with
`Expected 1 fields in line 9, saw 23`. Lines end with a trailing tab.

## Dif_<pdb>.fxout: per-run ΔΔG (mutant − WT)

One row per run per mutation set. `Pdb` = `<pdb>_<set index>_<run index>.pdb`
(set index starts at 1; run index starts at 0).

| Column | |
|---|---|
| `Pdb` | e.g. `scn1a_wt_Repair_1_0.pdb` |
| `total energy` | ΔΔG for this run (kcal/mol) |
| energy terms | `Backbone Hbond`, `Sidechain Hbond`, `Van der Waals`, `Electrostatics`, `Solvation Polar`, `Solvation Hydrophobic`, `Van der Waals clashes`, `entropy sidechain`, `entropy mainchain`, `sloop_entropy`, `mloop_entropy`, `cis_bond`, `torsional clash`, `backbone clash`, `helix dipole`, `water bridge`, `disulfide`, `electrostatic kon`, `partial covalent bonds`, `energy Ionisation`, `Entropy Complex` |

There is **no** `SD` column and **no** `Stability` column.

## Average_<pdb>.fxout: mean over runs

One row per mutation set. `Pdb` = `<pdb>_<set index>`.
Columns: `Pdb`, `SD`, `total energy`, followed by the same energy terms as Dif.

- `total energy` = the mean of the Dif `total energy` values. For G177A the mean of
  3.89037, 3.91906, 3.94479, 3.91963 and 3.88718 is 3.91221, and the file gives 3.9122.
- `SD` = **population** SD of those values (G177A 0.0212937).

## Raw_<pdb>.fxout: absolute energies

Absolute total energies of each WT and mutant model per run. This is not ΔΔG.

## PdbList_<pdb>.fxout

The list of PDB models generated.
