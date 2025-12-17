#!/usr/bin/env python3
"""
FoldX Statistical Analysis Script
==================================
Performs comprehensive statistical analysis on FoldX ΔΔG results.
Includes group comparisons, ROC analysis, and visualization.

Usage:
    python 05_statistical_analysis.py <results.csv> [options]

Requires:
    numpy, pandas, scipy, matplotlib (optional for plots)
"""

import os
import sys
import argparse
import numpy as np

# Check for optional dependencies
try:
    import pandas as pd
    HAS_PANDAS = True
except ImportError:
    HAS_PANDAS = False

try:
    from scipy import stats
    HAS_SCIPY = True
except ImportError:
    HAS_SCIPY = False

try:
    import matplotlib.pyplot as plt
    HAS_MATPLOTLIB = True
except ImportError:
    HAS_MATPLOTLIB = False


def load_results(filepath):
    """
    Load FoldX results from CSV file.

    Args:
        filepath: Path to CSV file

    Returns:
        pandas DataFrame or list of dictionaries
    """
    if HAS_PANDAS:
        return pd.read_csv(filepath)
    else:
        # Fallback to basic CSV parsing
        import csv
        with open(filepath, 'r') as f:
            reader = csv.DictReader(f)
            return list(reader)


def calculate_group_statistics(data, group_col='classification', value_col='ddg_median'):
    """
    Calculate statistics for each group.

    Args:
        data: DataFrame or list of dictionaries
        group_col: Column name for grouping
        value_col: Column name for values

    Returns:
        Dictionary with group statistics
    """
    if HAS_PANDAS:
        groups = data.groupby(group_col)[value_col]
        return {
            name: {
                'n': len(group),
                'mean': group.mean(),
                'median': group.median(),
                'std': group.std(),
                'min': group.min(),
                'max': group.max()
            }
            for name, group in groups
        }
    else:
        # Fallback implementation
        from collections import defaultdict
        groups = defaultdict(list)
        for row in data:
            if group_col in row and value_col in row:
                groups[row[group_col]].append(float(row[value_col]))

        results = {}
        for name, values in groups.items():
            arr = np.array(values)
            results[name] = {
                'n': len(arr),
                'mean': np.mean(arr),
                'median': np.median(arr),
                'std': np.std(arr, ddof=1) if len(arr) > 1 else 0,
                'min': np.min(arr),
                'max': np.max(arr)
            }
        return results


def mann_whitney_test(group1, group2):
    """
    Perform Mann-Whitney U test.

    Args:
        group1, group2: Arrays of values

    Returns:
        Dictionary with test results
    """
    if not HAS_SCIPY:
        return {'error': 'scipy not available'}

    statistic, pvalue = stats.mannwhitneyu(group1, group2, alternative='greater')

    # Calculate effect size (rank-biserial correlation)
    n1, n2 = len(group1), len(group2)
    effect_size = 1 - (2 * statistic) / (n1 * n2)

    return {
        'statistic': statistic,
        'pvalue': pvalue,
        'effect_size': effect_size,
        'n1': n1,
        'n2': n2
    }


def calculate_roc(y_true, y_score):
    """
    Calculate ROC curve and AUC.

    Args:
        y_true: Binary labels (1 for positive, 0 for negative)
        y_score: Continuous scores

    Returns:
        Dictionary with ROC metrics
    """
    if not HAS_SCIPY:
        return {'error': 'scipy not available'}

    # Sort by score
    sorted_indices = np.argsort(y_score)[::-1]
    y_true = np.array(y_true)[sorted_indices]
    y_score = np.array(y_score)[sorted_indices]

    # Calculate TPR and FPR
    tpr_list = []
    fpr_list = []
    thresholds = []

    n_pos = np.sum(y_true == 1)
    n_neg = np.sum(y_true == 0)

    tp = 0
    fp = 0

    for i, (score, label) in enumerate(zip(y_score, y_true)):
        if label == 1:
            tp += 1
        else:
            fp += 1

        tpr_list.append(tp / n_pos if n_pos > 0 else 0)
        fpr_list.append(fp / n_neg if n_neg > 0 else 0)
        thresholds.append(score)

    # Calculate AUC using trapezoidal rule
    auc = 0
    for i in range(1, len(fpr_list)):
        auc += (fpr_list[i] - fpr_list[i-1]) * (tpr_list[i] + tpr_list[i-1]) / 2

    # Find optimal threshold (Youden's J)
    j_scores = np.array(tpr_list) - np.array(fpr_list)
    optimal_idx = np.argmax(j_scores)
    optimal_threshold = thresholds[optimal_idx]

    return {
        'auc': auc,
        'optimal_threshold': optimal_threshold,
        'optimal_tpr': tpr_list[optimal_idx],
        'optimal_fpr': fpr_list[optimal_idx],
        'fpr': fpr_list,
        'tpr': tpr_list,
        'thresholds': thresholds
    }


def quality_control_analysis(data, value_col='ddg_median', iqr_col='ddg_iqr', n_col='n_replicates'):
    """
    Perform quality control analysis.

    Args:
        data: DataFrame or list of dictionaries

    Returns:
        Dictionary with QC results
    """
    if HAS_PANDAS:
        high_variance = data[data[iqr_col] > 3.0]
        low_reps = data[data[n_col] < 5]
        extreme = data[(data[value_col] > 15) | (data[value_col] < -15)]

        return {
            'high_variance': high_variance[['variant', value_col, iqr_col]].to_dict('records'),
            'low_replicates': low_reps[['variant', n_col]].to_dict('records'),
            'extreme_values': extreme[['variant', value_col]].to_dict('records'),
            'n_high_variance': len(high_variance),
            'n_low_replicates': len(low_reps),
            'n_extreme': len(extreme)
        }
    else:
        high_variance = []
        low_reps = []
        extreme = []

        for row in data:
            if float(row.get(iqr_col, 0)) > 3.0:
                high_variance.append(row)
            if int(row.get(n_col, 10)) < 5:
                low_reps.append(row)
            val = float(row.get(value_col, 0))
            if val > 15 or val < -15:
                extreme.append(row)

        return {
            'high_variance': high_variance,
            'low_replicates': low_reps,
            'extreme_values': extreme,
            'n_high_variance': len(high_variance),
            'n_low_replicates': len(low_reps),
            'n_extreme': len(extreme)
        }


def create_boxplot(data, group_col='classification', value_col='ddg_median', output_file='boxplot.png'):
    """
    Create boxplot of ΔΔG by group.
    """
    if not HAS_MATPLOTLIB or not HAS_PANDAS:
        print("Matplotlib and pandas required for plotting")
        return

    fig, ax = plt.subplots(figsize=(8, 6))

    groups = data.groupby(group_col)[value_col]
    group_names = list(groups.groups.keys())
    group_data = [groups.get_group(name).values for name in group_names]

    bp = ax.boxplot(group_data, labels=group_names, patch_artist=True)

    # Colors
    colors = {'pathogenic': '#E74C3C', 'benign': '#27AE60', 'unknown': '#95A5A6'}
    for patch, name in zip(bp['boxes'], group_names):
        patch.set_facecolor(colors.get(name, '#95A5A6'))
        patch.set_alpha(0.7)

    ax.axhline(y=1.0, color='red', linestyle='--', alpha=0.5, label='Destabilizing threshold')
    ax.axhline(y=-1.0, color='green', linestyle='--', alpha=0.5, label='Stabilizing threshold')

    ax.set_ylabel('ΔΔG (kcal/mol)')
    ax.set_title('FoldX ΔΔG by Variant Classification')
    ax.legend(loc='upper right')

    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f"Boxplot saved: {output_file}")


def create_roc_plot(roc_results, output_file='roc_curve.png'):
    """
    Create ROC curve plot.
    """
    if not HAS_MATPLOTLIB:
        print("Matplotlib required for plotting")
        return

    fig, ax = plt.subplots(figsize=(8, 6))

    ax.plot(roc_results['fpr'], roc_results['tpr'], 'b-', linewidth=2,
            label=f"ROC (AUC = {roc_results['auc']:.3f})")
    ax.plot([0, 1], [0, 1], 'k--', alpha=0.5, label='Random classifier')

    ax.scatter([roc_results['optimal_fpr']], [roc_results['optimal_tpr']],
               c='red', s=100, zorder=5,
               label=f"Optimal (threshold = {roc_results['optimal_threshold']:.2f})")

    ax.set_xlabel('False Positive Rate')
    ax.set_ylabel('True Positive Rate')
    ax.set_title('ROC Curve for Pathogenicity Prediction')
    ax.legend(loc='lower right')
    ax.set_xlim([0, 1])
    ax.set_ylim([0, 1])

    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f"ROC plot saved: {output_file}")


def main():
    parser = argparse.ArgumentParser(
        description='Statistical analysis of FoldX ΔΔG results',
        formatter_class=argparse.RawDescriptionHelpFormatter
    )

    parser.add_argument('input_file',
                        help='Input CSV file with FoldX results')
    parser.add_argument('--output', '-o',
                        default='analysis_report.txt',
                        help='Output report file')
    parser.add_argument('--group-col', '-g',
                        default='classification',
                        help='Column for grouping (default: classification)')
    parser.add_argument('--value-col', '-v',
                        default='ddg_median',
                        help='Column for values (default: ddg_median)')
    parser.add_argument('--plots', '-p',
                        action='store_true',
                        help='Generate plots (requires matplotlib)')

    args = parser.parse_args()

    if not HAS_PANDAS:
        print("Warning: pandas not available, using basic CSV parsing")

    # Load data
    print(f"Loading: {args.input_file}")
    data = load_results(args.input_file)

    if HAS_PANDAS:
        n_variants = len(data)
        print(f"Loaded {n_variants} variants")
    else:
        n_variants = len(data)
        print(f"Loaded {n_variants} variants")

    # Open report file
    with open(args.output, 'w') as report:
        report.write("=" * 70 + "\n")
        report.write("FoldX Statistical Analysis Report\n")
        report.write("=" * 70 + "\n\n")
        report.write(f"Input file: {args.input_file}\n")
        report.write(f"Total variants: {n_variants}\n\n")

        # Group statistics
        print("\nCalculating group statistics...")
        group_stats = calculate_group_statistics(data, args.group_col, args.value_col)

        report.write("-" * 70 + "\n")
        report.write("Group Statistics\n")
        report.write("-" * 70 + "\n")

        for name, stats in group_stats.items():
            report.write(f"\n{name.upper()} (n={stats['n']})\n")
            report.write(f"  Mean ± SD:  {stats['mean']:.3f} ± {stats['std']:.3f} kcal/mol\n")
            report.write(f"  Median:     {stats['median']:.3f} kcal/mol\n")
            report.write(f"  Range:      {stats['min']:.3f} to {stats['max']:.3f} kcal/mol\n")

            print(f"  {name}: median = {stats['median']:.2f} kcal/mol (n={stats['n']})")

        # Statistical tests
        if HAS_SCIPY and 'pathogenic' in group_stats and 'benign' in group_stats:
            print("\nPerforming statistical tests...")

            if HAS_PANDAS:
                path_vals = data[data[args.group_col] == 'pathogenic'][args.value_col].values
                ben_vals = data[data[args.group_col] == 'benign'][args.value_col].values
            else:
                path_vals = np.array([float(r[args.value_col]) for r in data
                                      if r.get(args.group_col) == 'pathogenic'])
                ben_vals = np.array([float(r[args.value_col]) for r in data
                                     if r.get(args.group_col) == 'benign'])

            mw_result = mann_whitney_test(path_vals, ben_vals)

            report.write("\n" + "-" * 70 + "\n")
            report.write("Statistical Comparison: Pathogenic vs Benign\n")
            report.write("-" * 70 + "\n")
            report.write(f"Mann-Whitney U test:\n")
            report.write(f"  U statistic:  {mw_result['statistic']:.1f}\n")
            report.write(f"  p-value:      {mw_result['pvalue']:.2e}\n")
            report.write(f"  Effect size:  {mw_result['effect_size']:.3f} (rank-biserial r)\n")

            print(f"  Mann-Whitney U: p = {mw_result['pvalue']:.2e}, r = {mw_result['effect_size']:.3f}")

            # ROC analysis
            if HAS_PANDAS:
                y_true = (data[args.group_col] == 'pathogenic').astype(int).values
                y_score = data[args.value_col].values
            else:
                y_true = np.array([1 if r.get(args.group_col) == 'pathogenic' else 0 for r in data])
                y_score = np.array([float(r[args.value_col]) for r in data])

            roc_result = calculate_roc(y_true, y_score)

            report.write(f"\nROC Analysis:\n")
            report.write(f"  AUC:               {roc_result['auc']:.3f}\n")
            report.write(f"  Optimal threshold: {roc_result['optimal_threshold']:.2f} kcal/mol\n")
            report.write(f"  TPR at optimal:    {roc_result['optimal_tpr']:.3f}\n")
            report.write(f"  FPR at optimal:    {roc_result['optimal_fpr']:.3f}\n")

            print(f"  ROC AUC: {roc_result['auc']:.3f}")

            # Create plots
            if args.plots and HAS_MATPLOTLIB:
                print("\nGenerating plots...")
                if HAS_PANDAS:
                    create_boxplot(data, args.group_col, args.value_col)
                create_roc_plot(roc_result)

        # Quality control
        print("\nRunning quality control...")
        qc_results = quality_control_analysis(data)

        report.write("\n" + "-" * 70 + "\n")
        report.write("Quality Control\n")
        report.write("-" * 70 + "\n")

        if qc_results['n_high_variance'] > 0:
            report.write(f"\n⚠ High variance variants (IQR > 3.0): {qc_results['n_high_variance']}\n")
            for v in qc_results['high_variance'][:5]:
                if isinstance(v, dict):
                    report.write(f"  - {v.get('variant', 'unknown')}: IQR = {v.get('ddg_iqr', 'N/A')}\n")
        else:
            report.write("\n✓ No high variance variants\n")

        if qc_results['n_low_replicates'] > 0:
            report.write(f"\n⚠ Low replicate count (<5): {qc_results['n_low_replicates']}\n")
        else:
            report.write("✓ All variants have sufficient replicates\n")

        if qc_results['n_extreme'] > 0:
            report.write(f"\n⚠ Extreme values (|ΔΔG| > 15): {qc_results['n_extreme']}\n")
        else:
            report.write("✓ No extreme ΔΔG values\n")

        report.write("\n" + "=" * 70 + "\n")
        report.write("End of Report\n")
        report.write("=" * 70 + "\n")

    print(f"\nReport saved: {args.output}")


if __name__ == '__main__':
    main()
