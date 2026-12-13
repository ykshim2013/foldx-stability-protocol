#!/usr/bin/env python3
"""
Full regression: parse an existing FoldX BuildModel results tree and compare it with
a reference table produced by a separate parser.

Use it to check this parser against results you already trust (e.g. after a FoldX
binary update or a code change). Nothing is bundled: supply your own data.

Reference TSV (tab-separated) columns:
    Variant      result-directory name, one row per directory
    ddG_mean     mean ddG over runs
    ddG_median   median over runs
    ddG_std      SAMPLE SD (n-1) over runs
    N_Runs       number of runs (0 = FoldX failed for this variant)

Usage:
    python3 regression_full.py --results-dir DIR --reference TSV
        [--tol 0.0005] [--exempt VARIANT:median ...] [--report CSV]
Exit code 0 = every variant agrees within the tolerance; 2 = data not found.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
from parse_foldx_results import parse_foldx_results  # noqa: E402



def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results-dir", required=True, help="one sub-directory per variant")
    ap.add_argument("--reference", required=True, help="reference TSV (columns in module docstring)")
    ap.add_argument("--tol", type=float, default=0.0005,
                    help="allowed |difference| (default 0.0005 = 3-decimal rounding)")
    ap.add_argument("--exempt", action="append", default=[], metavar="VARIANT:median",
                    help="exempt one field of one variant after you have investigated it; "
                         "only 'median' is supported. Repeatable.")
    ap.add_argument("--report", default=None, help="optional CSV with per-variant differences")
    a = ap.parse_args()
    TOL = a.tol + 1e-9
    exempt_median = set()
    for e in a.exempt:
        var, _, field = e.partition(":")
        if field != "median":
            sys.exit(f"ERROR: unsupported --exempt field in {e!r} (only 'median')")
        exempt_median.add(var)

    ref_path = Path(a.reference)
    if not Path(a.results_dir).is_dir() or not ref_path.is_file():
        print(f"REGRESSION: NOT RUN (not found: {a.results_dir} or {ref_path})")
        sys.exit(2)
    ref = pd.read_csv(ref_path, sep="\t").set_index("Variant")
    df = parse_foldx_results(a.results_dir, dir_glob="*")
    df["key"] = df["work_dir"].map(lambda p: Path(p).name)
    df = df.set_index("key")

    n_dirs = len(df)
    ok = df[df["status"] == "success"]
    common = ok.index.intersection(ref.index)
    cmp = pd.DataFrame({
        "ddg": ok.loc[common, "ddg"], "ref_mean": ref.loc[common, "ddG_mean"],
        "median": ok.loc[common, "ddg_median"], "ref_median": ref.loc[common, "ddG_median"],
        "sd_sample": ok.loc[common, "sd_sample"], "ref_std": ref.loc[common, "ddG_std"],
        "n_runs": ok.loc[common, "n_runs"], "ref_n": ref.loc[common, "N_Runs"],
    })
    cmp["d_mean"] = (cmp.ddg - cmp.ref_mean).abs()
    cmp["d_median"] = (cmp["median"] - cmp.ref_median).abs()
    cmp["d_sd"] = (cmp.sd_sample - cmp.ref_std).abs()
    cmp["n_ok"] = cmp.n_runs == cmp.ref_n
    median_exempt = cmp.index.isin(sorted(exempt_median))
    fails = cmp[(cmp.d_mean > TOL) | ((cmp.d_median > TOL) & ~median_exempt) | (cmp.d_sd > TOL) | ~cmp.n_ok]
    exempted = cmp[(cmp.d_median > TOL) & median_exempt]

    # Failures must agree: reference N_Runs == 0 <=> parser status != success
    ref_failed = set(ref.index[ref["N_Runs"] == 0])
    our_failed = set(df.index[df["status"] != "success"])
    failure_agreement = ref_failed == our_failed

    only_parsed = sorted(set(ok.index) - set(ref.index))
    only_ref = sorted(set(ref.index) - set(ok.index))
    not_ok = df[df["status"] != "success"]

    print("=" * 70)
    print(f"Result dirs parsed:            {n_dirs}")
    print(f"Parsed successfully:           {len(ok)}")
    print(f"Non-success statuses:          {dict(not_ok['status'].value_counts())}")
    print(f"Reference rows:                {len(ref)}")
    print(f"Compared (in both):            {len(cmp)}")
    print(f"Only in parsed results:        {only_parsed}")
    print(f"Only in reference:             {only_ref}")
    print(f"Max |Δ mean ΔΔG|:              {cmp.d_mean.max():.6f}")
    print(f"Max |Δ median|:                {cmp.d_median.max():.6f}")
    print(f"Max |Δ sample SD|:             {cmp.d_sd.max():.6f}")
    print(f"n_runs agreement:              {int(cmp.n_ok.sum())}/{len(cmp)}")
    print(f"Failed in both parsers:        {sorted(ref_failed & our_failed)}")
    print(f"Failure sets identical:        {failure_agreement}")
    print(f"Exempted (median, --exempt):   {list(exempted.index)}")
    print(f"Variants outside ±{TOL:.4f}:      {len(fails)}")
    print(f"Pearson r (ddg vs reference):  {cmp.ddg.corr(cmp.ref_mean):.6f}")
    print("=" * 70)
    if a.report:
        cmp.to_csv(a.report)
    if len(fails):
        print(fails.head(20))
    passed = len(fails) == 0 and len(cmp) > 0 and failure_agreement
    print("REGRESSION:", "PASS" if passed else "FAIL")
    sys.exit(0 if passed else 1)


if __name__ == "__main__":
    main()
