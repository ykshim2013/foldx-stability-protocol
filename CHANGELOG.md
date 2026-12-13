# Changelog

## 2.0.0 (2026-12-13)

### Added
- `skill/foldx-analysis/`: a tested Python pipeline, also usable as a Claude Code skill.
  - Reads FoldX 5.1 `.fxout` files: skips the banner and finds the `Pdb` header line.
  - Reports ΔΔG as the mean over runs from `Average_*.fxout`, with both the FoldX (population) SD
    and the sample SD, the number of runs, median, min and max.
  - Wild-type check against the structure before FoldX runs. Mismatched, missing, invalid or
    synonymous entries are excluded and listed in `wt_check_report.csv`.
  - Each BuildModel run saves its command, stdout, stderr and exit code (`foldx_output.log`).
  - FoldX lookup order: `--foldx`, then `$FOLDX`, then `PATH`, then known locations. A missing
    explicit path is an error.
  - Reference notes on FoldX 5.1 parameters (checked against `foldx --help`), commands and
    output file formats.
  - Tests: 19 unit tests on real FoldX 5.1 fixtures (no FoldX needed) and a full regression
    script for a 247-variant results tree.
- `CHANGELOG.md`.

### Changed
- README: added the v2 section, fixed the repository URL and the Quick Start script name
  (`04_extract_results.py`), and corrected the repository tree, which listed files that did not
  exist.
- README and `docs/INTERPRETATION.md`: removed the tables that mapped ΔΔG ranges to
  pathogenicity or ACMG codes, because no calibration supports them. Cited Gerasimavicius 2020,
  Pancotti 2022 and Pejaver 2022 instead. The group-comparison example is now labelled as an
  invented format example.
- `.gitignore`: keeps the test fixtures, which the `*.fxout` and `individual_list.txt` rules
  would otherwise exclude.
- `CITATION.cff`: version 2.0.0, repository URL.

### Validation (FoldX 5.1, macOS; see `skill/foldx-analysis/SKILL.md`)
- Parser regression on 247 SCN1A variants: 241/241 agree with a separately written parser
  (r = 1.000000). The same 6 FoldX failures appear in both.
- Fresh BuildModel runs reproduced stored per-run ΔΔG exactly.
- End-to-end reuse on a new protein (ZFHX3, PDB 2DA1).
- Not validated: accuracy against experimental ΔΔG.

### Unchanged
- v1 shell scripts (`scripts/01`–`05`). On real FoldX 5.1 Dif files, `04_extract_results.py`
  gives the same per-run values as the v2 parser.

## 1.0.0 (2025-12-17)
- Initial release.
