#!/usr/bin/env python3
"""
Parse FoldX BuildModel results.

Reads every result directory under --foldx-dir (default glob 'work_mutation_*',
the layout run_foldx_buildmodel.py writes) and extracts, for each mutation:

  ddg            mean total-energy difference over runs, from Average_*.fxout (kcal/mol)
  sd_foldx       FoldX 'SD' column from Average_*.fxout. This is the POPULATION SD
                 (denominator n), checked against per-run values.
  sd_sample      sample SD (denominator n-1) of the per-run values in Dif_*.fxout
  n_runs, ddg_median, ddg_min, ddg_max, abs_ddg
  ddg_runs_mean  mean recomputed from Dif_*.fxout; must match ddg to within 1e-3
  avg_<term>     the energy-term breakdown from Average_*.fxout

FoldX 5.x .fxout files begin with a banner, so the 'Pdb' header line is located
first (see foldx_io.read_fxout).

No pathogenic/benign or stabilising/destabilising labels are assigned. Any
ΔΔG threshold used for interpretation must be chosen and cited in the
analysis itself.

Usage:
    python parse_foldx_results.py --foldx-dir results/ --output summary.csv
    python parse_foldx_results.py --foldx-dir old_run/ --dir-glob '*' --output summary.csv
"""

import argparse
import re
import statistics
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from foldx_io import read_fxout, read_individual_list  # noqa: E402

CONSISTENCY_TOL = 1e-3  # FoldX writes about 6 significant figures

_DIF_NAME = re.compile(r"_(\d+)_(\d+)\.pdb$")   # <pdb>_<mutation index>_<run>.pdb
_AVG_NAME = re.compile(r"_(\d+)$")              # <pdb>_<mutation index>


def mutation_ids_for(work_dir):
    """Mutation labels: taken from individual_list.txt, falling back to the directory name."""
    il = work_dir / "individual_list.txt"
    if il.exists():
        try:
            return [",".join(s) for s in read_individual_list(il)]
        except OSError:
            pass
    m = re.search(r"([A-Z]-?\d+[A-Z])$", work_dir.name)
    return [m.group(1) if m else work_dir.name]


def parse_work_dir(work_dir):
    """Return one result dict for each mutation set in a BuildModel output directory."""
    dif_files = sorted(work_dir.glob("Dif_*.fxout"))
    avg_files = sorted(work_dir.glob("Average_*.fxout"))
    ids = mutation_ids_for(work_dir)

    if not dif_files or not avg_files:
        return [{"mutation_id": mid, "work_dir": str(work_dir), "status": "failed",
                 "error": "missing Dif_ or Average_ file"} for mid in ids]
    try:
        dif = read_fxout(dif_files[0])
        avg = read_fxout(avg_files[0])
    except (ValueError, pd.errors.ParserError) as e:
        return [{"mutation_id": mid, "work_dir": str(work_dir), "status": "parse_error",
                 "error": str(e)} for mid in ids]

    # Group the per-run Dif rows by mutation index (1-based in FoldX output).
    runs_by_idx = {}
    for _, row in dif.iterrows():
        m = _DIF_NAME.search(str(row["Pdb"]))
        idx = int(m.group(1)) if m else 1
        runs_by_idx.setdefault(idx, []).append(float(row["total energy"]))

    avg_by_idx = {}
    for _, row in avg.iterrows():
        m = _AVG_NAME.search(str(row["Pdb"]))
        avg_by_idx[int(m.group(1)) if m else 1] = row

    results = []
    for idx in sorted(set(runs_by_idx) | set(avg_by_idx)):
        mid = ids[idx - 1] if idx - 1 < len(ids) else f"{work_dir.name}#{idx}"
        rec = {"mutation_id": mid, "work_dir": str(work_dir), "status": "success", "error": None}
        runs = runs_by_idx.get(idx, [])
        arow = avg_by_idx.get(idx)
        if arow is None or not runs:
            rec.update(status="failed", error="mutation missing from Average_ or Dif_")
            results.append(rec)
            continue

        ddg = float(arow["total energy"])
        runs_mean = statistics.mean(runs)
        rec.update({
            "ddg": ddg,
            "abs_ddg": abs(ddg),
            "sd_foldx": float(arow["SD"]) if "SD" in arow else None,
            "sd_sample": statistics.stdev(runs) if len(runs) > 1 else None,
            "n_runs": len(runs),
            "ddg_runs_mean": runs_mean,
            "ddg_median": statistics.median(runs),
            "ddg_min": min(runs),
            "ddg_max": max(runs),
        })
        for col, val in arow.items():
            if col not in ("Pdb", "SD", "total energy"):
                rec["avg_" + col.replace(" ", "_")] = val
        if abs(runs_mean - ddg) > CONSISTENCY_TOL:
            rec.update(status="inconsistent",
                       error=f"Dif mean {runs_mean:.5f} != Average {ddg:.5f}")
        results.append(rec)
    return results


def split_mutation_id(mut_id):
    m = re.match(r"^([A-Z])([A-Za-z0-9])?(-?\d+)([A-Z])$", str(mut_id))
    if m and m.group(2) is not None and not m.group(2).isdigit():
        # FoldX code with chain: GA177A
        return pd.Series({"wt_aa": m.group(1), "chain": m.group(2),
                          "position": int(m.group(3)), "mut_aa": m.group(4)})
    m = re.match(r"^([A-Z])(-?\d+)([A-Z])$", str(mut_id))
    if m:
        return pd.Series({"wt_aa": m.group(1), "chain": None,
                          "position": int(m.group(2)), "mut_aa": m.group(3)})
    return pd.Series({"wt_aa": None, "chain": None, "position": None, "mut_aa": None})


def parse_foldx_results(foldx_dir, dir_glob="work_mutation_*"):
    foldx_dir = Path(foldx_dir)
    work_dirs = sorted(d for d in foldx_dir.glob(dir_glob) if d.is_dir())
    if not work_dirs:
        raise SystemExit(f"ERROR: no directories matching '{dir_glob}' in {foldx_dir}")
    print(f"Found {len(work_dirs)} result directories")
    rows = [r for d in work_dirs for r in parse_work_dir(d)]
    df = pd.DataFrame(rows)
    return pd.concat([df, df["mutation_id"].apply(split_mutation_id)], axis=1)


def summary_text(df):
    ok = df[df["status"] == "success"]
    lines = ["=" * 80, "FOLDX BUILDMODEL SUMMARY", "=" * 80,
             f"Total mutations: {len(df)}",
             f"Parsed successfully: {len(ok)}"]
    for status, n in df["status"].value_counts().items():
        if status != "success":
            lines.append(f"  {status}: {n}")
    if len(ok):
        d = ok["ddg"]
        lines += ["", "ΔΔG distribution (kcal/mol, mean over runs):",
                  f"  mean {d.mean():.3f} | median {d.median():.3f} | SD {d.std():.3f}",
                  f"  min {d.min():.3f} | Q1 {d.quantile(.25):.3f} | Q3 {d.quantile(.75):.3f} | max {d.max():.3f}",
                  "", "No threshold-based labels are applied; cite the thresholds you choose."]
    lines.append("=" * 80)
    return "\n".join(lines)


def main():
    p = argparse.ArgumentParser(description="Parse FoldX BuildModel results (ΔΔG)")
    p.add_argument("--foldx-dir", required=True, help="Directory containing result subdirectories")
    p.add_argument("--output", required=True, help="Output CSV")
    p.add_argument("--dir-glob", default="work_mutation_*",
                   help="Glob for result subdirectories (default: work_mutation_*)")
    a = p.parse_args()

    df = parse_foldx_results(a.foldx_dir, a.dir_glob)
    out = Path(a.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    text = summary_text(df)
    print(text)
    (out.parent / "foldx_analysis_summary.txt").write_text(text + "\n")
    print(f"✓ Results: {out}")
    bad = (df["status"] != "success").sum()
    sys.exit(1 if bad and bad == len(df) else 0)


if __name__ == "__main__":
    main()
