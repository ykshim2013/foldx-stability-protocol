# FoldX Parameters (verified against FoldX 5.1)

Every flag and default below was checked on 2026-12-11 against `foldx --help`
from the FoldX 5.1 binary at `/Applications/YASARA.app/Contents/yasara/plg/foldx`.
Re-check with `foldx --help` if you use a different FoldX build.

## Defaults that matter

| Flag | FoldX 5.1 default | Meaning / note |
|---|---|---|
| `--numberOfRuns` | **1** | The skill sets **5** explicitly. Always pass it |
| `--water` | **-IGNORE** | Values: `-CRYSTAL` (read PDB waters), `-PREDICT` (predict water bridges), `-IGNORE`, `-COMPARE`. **The value includes the leading dash**: `--water=-PREDICT` |
| `--vdwDesign` | **2** | 0 = very soft, 1 = medium soft, 2 = strong ("used for design") |
| `--temperature` | 298 (K) | |
| `--pH` | 7 | |
| `--ionStrength` | 0.05 (M) | |
| `--out-pdb` | 1 (true) | Set `--out-pdb=false` to skip writing mutant PDBs. The flag `--pdb-out` does **not** exist |
| `--pdb-dir` | `./` | |
| `--output-dir` | `./` | |
| `--output-file` | `""` | |
| `--clashCapDesign` | 5.0 | Maximum clash penalty per atom |
| `--mutant-file` | — | Not listed in `--help`, but accepted by BuildModel (used in completed SCN1A runs; `individual_list.txt`) |

## Recommended BuildModel call

```bash
foldx --command=BuildModel --pdb=<structure_Repair.pdb> \
      --mutant-file=individual_list.txt --numberOfRuns=5
```

Leave the other defaults alone unless you have a documented reason. Report every
non-default setting in the Methods section.

## Run-to-run variability

- `Average_*.fxout` → `SD` is the **population** SD (denominator n) of the
  per-run total-energy values. This was confirmed on 3 SCN1A variants: A104D runs give
  population SD 0.84728 = FoldX SD 0.847276, while the sample SD is 0.94728.
- `parse_foldx_results.py` reports both `sd_foldx` (population) and `sd_sample`
  (n−1). State which one you report.

## Thresholds

The skill does **not** label variants as stabilising/destabilising or
pathogenic/benign. No threshold is built into the code. If a study applies a
ΔΔG cut-off, choose it from the literature and cite it.

Relevant literature (verified via PubMed):
- Gerasimavicius L, Liu X, Marsh JA. Identification of pathogenic missense
  mutations using protein stability predictors. *Sci Rep.* 2020;10:15387.
  PMID 32958805. Evaluates ΔΔG predictors, FoldX included, for pathogenicity.
  Stabilising changes can also be pathogenic, so a negative ΔΔG is not evidence
  that a variant is benign.
- Pancotti C, et al. Predicting protein stability changes upon single-point
  mutation: a thorough comparison of the available tools on a new dataset.
  *Brief Bioinform.* 2022;23(2):bbab555. PMID 35021190. The S669 benchmark set.

## References

- Schymkowitz J, et al. The FoldX web server: an online force field.
  *Nucleic Acids Res.* 2005;33:W382-W388.
- Guerois R, Nielsen JE, Serrano L. Predicting changes in the stability of
  proteins and protein complexes. *J Mol Biol.* 2002;320:369-387.
- Delgado J, et al. FoldX 5.0: working with RNA, small molecules and a new
  graphical interface. *Bioinformatics.* 2019;35:4168-4169.
