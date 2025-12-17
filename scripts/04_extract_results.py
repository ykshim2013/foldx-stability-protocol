#!/usr/bin/env python3
"""
FoldX Result Extraction Script
==============================
Extracts ΔΔG values from FoldX BuildModel output files and generates
a summary CSV with statistical analysis.

Usage:
    python 04_extract_results.py <results_dir> [--output summary.csv]

Output:
    CSV file with columns: variant, n_replicates, ddg_mean, ddg_median,
    ddg_std, ddg_iqr, ddg_min, ddg_max
"""

import os
import sys
import argparse
import numpy as np
from pathlib import Path


def parse_dif_file(filepath):
    """
    Parse FoldX Dif_*.fxout file to extract ΔΔG values.

    The Dif file contains energy differences between mutant and wildtype.
    Format is tab-separated with the total ΔΔG in column 2.

    Args:
        filepath: Path to the Dif_*.fxout file

    Returns:
        list of ΔΔG values (floats), or empty list if parsing fails
    """
    ddg_values = []

    try:
        with open(filepath, 'r') as f:
            for line in f:
                # Skip header line
                if line.startswith('Pdb') or line.strip() == '':
                    continue

                parts = line.split('\t')
                if len(parts) >= 2:
                    try:
                        # Column 2 (index 1) is total ΔΔG
                        ddg = float(parts[1])
                        ddg_values.append(ddg)
                    except (ValueError, IndexError):
                        continue
    except Exception as e:
        print(f"Warning: Could not parse {filepath}: {e}")

    return ddg_values


def calculate_statistics(ddg_values):
    """
    Calculate summary statistics for ΔΔG values.

    Args:
        ddg_values: List of ΔΔG values

    Returns:
        Dictionary with statistical measures
    """
    if not ddg_values:
        return None

    values = np.array(ddg_values)

    return {
        'n_replicates': len(values),
        'ddg_mean': np.mean(values),
        'ddg_median': np.median(values),
        'ddg_std': np.std(values, ddof=1) if len(values) > 1 else 0.0,
        'ddg_iqr': np.percentile(values, 75) - np.percentile(values, 25),
        'ddg_min': np.min(values),
        'ddg_max': np.max(values),
        'ddg_values': values.tolist()
    }


def find_dif_file(variant_dir):
    """
    Find the Dif_*.fxout file in a variant directory.

    Args:
        variant_dir: Path to variant result directory

    Returns:
        Path to Dif file, or None if not found
    """
    for filename in os.listdir(variant_dir):
        if filename.startswith('Dif_') and filename.endswith('.fxout'):
            return os.path.join(variant_dir, filename)
    return None


def extract_all_results(results_dir, verbose=True):
    """
    Extract ΔΔG results from all variant directories.

    Args:
        results_dir: Path to directory containing variant subdirectories
        verbose: Print progress messages

    Returns:
        List of dictionaries with variant results
    """
    results = []
    results_path = Path(results_dir)

    if not results_path.exists():
        print(f"Error: Results directory not found: {results_dir}")
        return results

    # Find all variant directories
    variant_dirs = [d for d in results_path.iterdir() if d.is_dir()]

    if verbose:
        print(f"Found {len(variant_dirs)} variant directories")

    for variant_dir in sorted(variant_dirs):
        variant_name = variant_dir.name

        # Find Dif file
        dif_file = find_dif_file(variant_dir)

        if not dif_file:
            if verbose:
                print(f"  Warning: No Dif file for {variant_name}")
            continue

        # Parse ΔΔG values
        ddg_values = parse_dif_file(dif_file)

        if not ddg_values:
            if verbose:
                print(f"  Warning: No ΔΔG values in {variant_name}")
            continue

        # Calculate statistics
        stats = calculate_statistics(ddg_values)

        if stats:
            stats['variant'] = variant_name
            results.append(stats)

            if verbose:
                print(f"  {variant_name}: ΔΔG = {stats['ddg_median']:.2f} ± "
                      f"{stats['ddg_iqr']:.2f} kcal/mol (n={stats['n_replicates']})")

    return results


def save_results_csv(results, output_file):
    """
    Save results to CSV file.

    Args:
        results: List of result dictionaries
        output_file: Path to output CSV file
    """
    if not results:
        print("No results to save")
        return

    # Define column order
    columns = ['variant', 'n_replicates', 'ddg_mean', 'ddg_median',
               'ddg_std', 'ddg_iqr', 'ddg_min', 'ddg_max']

    with open(output_file, 'w') as f:
        # Write header
        f.write(','.join(columns) + '\n')

        # Write data
        for result in results:
            row = [str(result.get(col, '')) for col in columns]
            # Format numeric values
            for i, col in enumerate(columns):
                if col != 'variant' and col != 'n_replicates':
                    try:
                        row[i] = f"{float(row[i]):.4f}"
                    except (ValueError, TypeError):
                        pass
            f.write(','.join(row) + '\n')

    print(f"Saved {len(results)} variants to {output_file}")


def print_summary(results):
    """
    Print summary statistics for all results.

    Args:
        results: List of result dictionaries
    """
    if not results:
        print("No results to summarize")
        return

    # Extract median values
    medians = [r['ddg_median'] for r in results]

    print("\n" + "=" * 60)
    print("Summary Statistics")
    print("=" * 60)
    print(f"Total variants:     {len(results)}")
    print(f"Mean ΔΔG:           {np.mean(medians):.2f} kcal/mol")
    print(f"Median ΔΔG:         {np.median(medians):.2f} kcal/mol")
    print(f"Range:              {np.min(medians):.2f} to {np.max(medians):.2f} kcal/mol")

    # Classification counts
    destabilizing = sum(1 for m in medians if m > 1.0)
    neutral = sum(1 for m in medians if -1.0 <= m <= 1.0)
    stabilizing = sum(1 for m in medians if m < -1.0)

    print(f"\nClassification (based on ΔΔG thresholds):")
    print(f"  Destabilizing (>1.0):   {destabilizing} ({100*destabilizing/len(results):.1f}%)")
    print(f"  Neutral (-1.0 to 1.0):  {neutral} ({100*neutral/len(results):.1f}%)")
    print(f"  Stabilizing (<-1.0):    {stabilizing} ({100*stabilizing/len(results):.1f}%)")

    # Quality control
    high_variance = sum(1 for r in results if r['ddg_iqr'] > 3.0)
    low_reps = sum(1 for r in results if r['n_replicates'] < 5)

    if high_variance > 0 or low_reps > 0:
        print(f"\nQuality Control Warnings:")
        if high_variance > 0:
            print(f"  ⚠ {high_variance} variants with high variance (IQR > 3.0)")
        if low_reps > 0:
            print(f"  ⚠ {low_reps} variants with <5 replicates")

    print("=" * 60)


def main():
    parser = argparse.ArgumentParser(
        description='Extract ΔΔG values from FoldX BuildModel results',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
    python 04_extract_results.py results/
    python 04_extract_results.py results/ --output foldx_summary.csv
    python 04_extract_results.py results/ --quiet
        """
    )

    parser.add_argument('results_dir',
                        help='Directory containing variant result subdirectories')
    parser.add_argument('--output', '-o',
                        default='foldx_results.csv',
                        help='Output CSV file (default: foldx_results.csv)')
    parser.add_argument('--quiet', '-q',
                        action='store_true',
                        help='Suppress progress messages')
    parser.add_argument('--raw', '-r',
                        action='store_true',
                        help='Include raw ΔΔG values in output')

    args = parser.parse_args()

    # Extract results
    print(f"Extracting FoldX results from: {args.results_dir}")
    results = extract_all_results(args.results_dir, verbose=not args.quiet)

    if not results:
        print("No results found")
        sys.exit(1)

    # Save to CSV
    save_results_csv(results, args.output)

    # Print summary
    if not args.quiet:
        print_summary(results)


if __name__ == '__main__':
    main()
