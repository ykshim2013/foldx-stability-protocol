#!/usr/bin/env python3
"""
FoldX BuildModel - Variant Stability Analysis

Runs FoldX BuildModel to calculate ΔΔG for protein variants.

Official FoldX command:
    foldx --command=BuildModel --pdb=<structure_Repair.pdb> --mutant-file=<mutation.txt> --numberOfRuns=5

Note: the FoldX 5.1 default for --numberOfRuns is 1 (from `foldx --help`); this
script sets 5 explicitly. Before each run, every mutation is checked for the
right wild-type residue in the structure. A mismatch is marked 'wt_mismatch'
and that mutation is not run (--skip-wt-check turns this off). FoldX
stdout/stderr go to work_dir/foldx_output.log.

Usage:
    python run_foldx_buildmodel.py --structure structure_Repair.pdb --mutation-dir mutations/ --output results/

Author: FoldX Analysis Skill
"""

import argparse
import subprocess
import shutil
from pathlib import Path
from multiprocessing import Pool, cpu_count
import pandas as pd
import time
from datetime import datetime
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from foldx_io import (  # noqa: E402
    read_pdb_residues, read_individual_list, parse_mutation, check_wild_type, find_foldx,
)


def wt_problems(mutation_file, residues):
    """Return a list of strings describing wild-type mismatches (empty list if all OK)."""
    problems = []
    for mset in read_individual_list(mutation_file):
        for code in mset:
            try:
                wt, chain, pos, _mut = parse_mutation(code)
            except ValueError as e:
                problems.append(str(e))
                continue
            ok, observed = check_wild_type(residues, wt, chain, pos)
            if not ok:
                problems.append(f"{code}: structure has {observed or 'no residue'} at {chain}{pos}")
    return problems


def run_buildmodel_single(args):
    """
    Run FoldX BuildModel for a single mutation

    Args:
        args: Tuple of (mutation_file, structure_file, output_dir, n_runs, foldx_exe)

    Returns:
        dict: Results including status and output files
    """
    mutation_file, structure_file, output_dir, n_runs, foldx_exe, residues = args

    mutation_file = Path(mutation_file)
    structure_file = Path(structure_file)
    output_dir = Path(output_dir)

    mutation_id = mutation_file.stem
    work_dir = output_dir / f"work_{mutation_id}"

    if residues is not None:
        problems = wt_problems(mutation_file, residues)
        if problems:
            return {'mutation_id': mutation_id, 'mutation_file': str(mutation_file),
                    'status': 'wt_mismatch', 'error': '; '.join(problems),
                    'output_dir': None, 'returncode': None}

    # Create mutation working directory
    work_dir.mkdir(parents=True, exist_ok=True)

    # Copy structure and mutation file
    work_structure = work_dir / structure_file.name
    work_mutation = work_dir / "individual_list.txt"

    shutil.copy(structure_file, work_structure)
    shutil.copy(mutation_file, work_mutation)

    # FoldX BuildModel command (official)
    cmd = [
        str(foldx_exe),
        '--command=BuildModel',
        f'--pdb={structure_file.name}',
        '--mutant-file=individual_list.txt',
        f'--numberOfRuns={n_runs}'
    ]

    result_data = {
        'mutation_id': mutation_id,
        'mutation_file': str(mutation_file),
        'status': 'failed',
        'error': None,
        'output_dir': str(work_dir),
        'returncode': None
    }

    try:
        result = subprocess.run(
            cmd,
            cwd=str(work_dir),
            capture_output=True,
            text=True,
            timeout=600  # 10 minute timeout per mutation
        )
        result_data['returncode'] = result.returncode
        (work_dir / "foldx_output.log").write_text(
            "$ " + " ".join(cmd) + "\n\n--- stdout ---\n" + result.stdout
            + "\n--- stderr ---\n" + result.stderr)

        # Check for output files
        dif_file = list(work_dir.glob("Dif_*.fxout"))
        avg_file = list(work_dir.glob("Average_*.fxout"))

        if dif_file and avg_file:
            result_data['status'] = 'success'
            result_data['dif_file'] = str(dif_file[0])
            result_data['avg_file'] = str(avg_file[0])
        else:
            tail = (result.stdout + result.stderr).strip().splitlines()[-3:]
            result_data['error'] = 'No output files generated: ' + ' | '.join(tail)

    except subprocess.TimeoutExpired:
        result_data['error'] = 'Timeout (>600s)'
    except Exception as e:
        result_data['error'] = str(e)

    return result_data


def process_mutations_parallel(mutation_files, structure_file, output_dir, n_runs=5, workers=None,
                               foldx_exe=None, check_wt=True):
    """
    Process mutations in parallel

    Args:
        mutation_files: List of mutation file paths
        structure_file: Path to repaired PDB structure
        output_dir: Output directory
        n_runs: Number of FoldX runs (default: 5)
        workers: Number of parallel workers (default: cpu_count - 1)
        foldx_exe: Path to FoldX executable

    Returns:
        list: Results for all mutations
    """
    if workers is None:
        workers = max(1, cpu_count() - 1)

    foldx_exe = find_foldx(foldx_exe)
    print(f"FoldX executable: {foldx_exe}")

    print(f"Processing {len(mutation_files)} mutations")
    print(f"Parallel workers: {workers}")
    print(f"FoldX runs per mutation: {n_runs}")

    residues = read_pdb_residues(structure_file) if check_wt else None
    if residues is not None:
        print(f"WT check: {len(residues)} residues read from structure")

    # Prepare arguments
    args_list = [
        (mut_file, structure_file, output_dir, n_runs, foldx_exe, residues)
        for mut_file in mutation_files
    ]

    # Run in parallel
    with Pool(processes=workers) as pool:
        results = pool.map(run_buildmodel_single, args_list)

    return results


def main():
    parser = argparse.ArgumentParser(
        description='Run FoldX BuildModel for variant stability analysis'
    )
    parser.add_argument(
        '--structure',
        required=True,
        help='Input repaired PDB structure (*_Repair.pdb)'
    )
    parser.add_argument(
        '--mutation-dir',
        required=True,
        help='Directory containing mutation files'
    )
    parser.add_argument(
        '--output',
        required=True,
        help='Output directory for results'
    )
    parser.add_argument(
        '--n-runs',
        type=int,
        default=5,
        help='Number of FoldX runs per mutation (default: 5)'
    )
    parser.add_argument(
        '--workers',
        type=int,
        help='Number of parallel workers (default: cpu_count - 1)'
    )
    parser.add_argument(
        '--foldx',
        help='Path to FoldX executable (optional)'
    )
    parser.add_argument(
        '--skip-wt-check',
        action='store_true',
        help='Do not check that wild-type residues match the structure (not recommended)'
    )

    args = parser.parse_args()

    print("="*80)
    print("FoldX BuildModel - Variant Stability Analysis")
    print("="*80)
    print(f"Start time: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")

    # Check structure
    structure_file = Path(args.structure)
    if not structure_file.exists():
        print(f"ERROR: Structure file not found: {structure_file}")
        sys.exit(1)

    if not structure_file.name.endswith('_Repair.pdb'):
        print(f"WARNING: Structure should be RepairPDB output (*_Repair.pdb)")
        print(f"Current: {structure_file.name}")

    print(f"✓ Structure: {structure_file}")

    # Load mutation files
    mutation_dir = Path(args.mutation_dir)
    mutation_files = sorted(mutation_dir.glob("mutation_*.txt"))

    if not mutation_files:
        print(f"ERROR: No mutation files found in {mutation_dir}")
        sys.exit(1)

    print(f"✓ Loaded {len(mutation_files)} mutation files")

    # Create output directory
    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Process mutations
    start_time = time.time()

    results = process_mutations_parallel(
        mutation_files,
        structure_file,
        output_dir,
        args.n_runs,
        args.workers,
        Path(args.foldx) if args.foldx else None,
        not args.skip_wt_check
    )

    elapsed_time = time.time() - start_time

    # Save results summary
    results_df = pd.DataFrame(results)
    results_file = output_dir / "buildmodel_results.csv"
    results_df.to_csv(results_file, index=False)

    # Summary
    n_success = (results_df['status'] == 'success').sum()
    n_wt = (results_df['status'] == 'wt_mismatch').sum()
    n_failed = len(results_df) - n_success - n_wt

    print("\n" + "="*80)
    print("COMPLETE")
    print("="*80)
    print(f"Total mutations: {len(results_df)}")
    print(f"Successful: {n_success}")
    print(f"WT mismatch (not run): {n_wt}")
    print(f"Failed: {n_failed}")
    print(f"Total runtime: {elapsed_time/60:.1f} minutes")
    print(f"Average time per mutation: {elapsed_time/len(results_df):.1f} seconds")
    print(f"\n✓ Results saved: {results_file}")
    print("\nNext step:")
    print("  python scripts/parse_foldx_results.py --foldx-dir <output_dir>")


if __name__ == "__main__":
    main()
