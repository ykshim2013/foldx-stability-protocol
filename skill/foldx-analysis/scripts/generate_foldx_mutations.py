#!/usr/bin/env python3
"""
Generate FoldX Mutation Files

Creates individual_list mutation files for FoldX BuildModel from variant CSV.

Official FoldX mutation file format:
    <WT_AA><Chain><Position><Mut_AA>;

Example:
    RA45Q;

Usage:
    python generate_foldx_mutations.py --variants variants.csv --output mutation_files/

Input CSV must have columns: wt_aa, position, mut_aa
Optional column: chain (default: 'A')

Wild-type check (recommended): pass --pdb <structure_Repair.pdb>. Each
variant's wt_aa is compared with the residue at (chain, position) in the
structure. Mismatches and missing residues are written to
wt_check_report.csv and no mutation file is made for them. --strict
makes the script exit instead. Position must use the STRUCTURE's residue
numbering, which can differ from UniProt numbering (for example NMR constructs or
AlphaFold fragments).

Author: FoldX Analysis Skill
"""

import argparse
import pandas as pd
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from foldx_io import VALID_AA, read_pdb_residues, check_wild_type  # noqa: E402


def generate_foldx_mutation_file(wt_aa, position, mut_aa, chain='A'):
    """
    Generate FoldX mutation file content (official format)

    Args:
        wt_aa: Wild-type amino acid (single letter)
        position: Residue position (integer)
        mut_aa: Mutant amino acid (single letter)
        chain: Chain identifier (default: 'A')

    Returns:
        str: Mutation file content
    """
    # FoldX official format: <WT_AA><Chain><Position><Mut_AA>;
    mutation_line = f"{wt_aa}{chain}{position}{mut_aa};\n"
    return mutation_line


def create_mutation_files(variants_csv, output_dir, chain='A', pdb=None, strict=False):
    """
    Create FoldX mutation files for all variants

    Args:
        variants_csv: Path to variant CSV file
        output_dir: Output directory for mutation files
        chain: Chain identifier (default: 'A')

    Returns:
        DataFrame: Mutation file information
    """
    # Load variants
    df = pd.read_csv(variants_csv)

    # Validate required columns
    required_cols = ['wt_aa', 'position', 'mut_aa']
    if not all(col in df.columns for col in required_cols):
        print(f"ERROR: Missing required columns in CSV")
        print(f"Required: {required_cols}")
        print(f"Found: {list(df.columns)}")
        sys.exit(1)

    # Filter to missense variants
    df_missense = df[df['wt_aa'].notna() & df['mut_aa'].notna()].copy()

    print(f"Loaded {len(df_missense)} missense variants")

    # Use chain column if available
    if 'chain' in df_missense.columns:
        df_missense['chain'] = df_missense['chain'].fillna(chain)
    else:
        df_missense['chain'] = chain

    # Create output directory
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    residues = read_pdb_residues(pdb) if pdb else None
    if residues is not None:
        print(f"WT check against {pdb}: {len(residues)} residues read")

    mutation_info = []
    wt_report = []

    for i, row in df_missense.iterrows():
        wt_aa = str(row['wt_aa']).strip().upper()
        position = int(row['position'])
        mut_aa = str(row['mut_aa']).strip().upper()
        chain_id = str(row['chain']).strip()

        if wt_aa not in VALID_AA or mut_aa not in VALID_AA:
            wt_report.append({'index': i, 'mutation_id': f"{wt_aa}{position}{mut_aa}", 'chain': chain_id,
                              'expected_wt': wt_aa, 'observed': None, 'problem': 'invalid amino acid code'})
            continue
        if wt_aa == mut_aa:
            wt_report.append({'index': i, 'mutation_id': f"{wt_aa}{position}{mut_aa}", 'chain': chain_id,
                              'expected_wt': wt_aa, 'observed': None, 'problem': 'synonymous (wt == mut)'})
            continue
        if residues is not None:
            ok, observed = check_wild_type(residues, wt_aa, chain_id, position)
            if not ok:
                wt_report.append({'index': i, 'mutation_id': f"{wt_aa}{position}{mut_aa}", 'chain': chain_id,
                                  'expected_wt': wt_aa, 'observed': observed,
                                  'problem': 'residue absent from structure' if observed is None else 'WT mismatch'})
                continue

        # Generate mutation content
        mutation_content = generate_foldx_mutation_file(
            wt_aa, position, mut_aa, chain_id
        )

        # Create mutation file
        mutation_id = f"{wt_aa}{position}{mut_aa}"
        mutation_file = output_dir / f"mutation_{i:04d}_{mutation_id}.txt"

        with open(mutation_file, 'w') as f:
            f.write(mutation_content)

        mutation_info.append({
            'index': i,
            'mutation_id': mutation_id,
            'wt_aa': wt_aa,
            'position': position,
            'mut_aa': mut_aa,
            'chain': chain_id,
            'mutation_file': str(mutation_file),
            'pathogenicity_category': row.get('pathogenicity_category', 'Unknown'),
            'clinical_significance': row.get('clinical_significance', 'Unknown')
        })

    if wt_report:
        rep = output_dir / "wt_check_report.csv"
        pd.DataFrame(wt_report).to_csv(rep, index=False)
        print(f"WARNING: {len(wt_report)} variant(s) excluded; see {rep}")
        if strict:
            print("ERROR: --strict set and excluded variants exist")
            sys.exit(2)

    print(f"✓ Generated {len(mutation_info)} mutation files")

    return pd.DataFrame(mutation_info)


def main():
    parser = argparse.ArgumentParser(
        description='Generate FoldX mutation files from variant CSV'
    )
    parser.add_argument(
        '--variants',
        required=True,
        help='Input variant CSV file (requires: wt_aa, position, mut_aa)'
    )
    parser.add_argument(
        '--output',
        required=True,
        help='Output directory for mutation files'
    )
    parser.add_argument(
        '--chain',
        default='A',
        help='Chain identifier (default: A)'
    )
    parser.add_argument(
        '--pdb',
        help='Repaired structure for the wild-type residue check (recommended)'
    )
    parser.add_argument(
        '--strict',
        action='store_true',
        help='Exit with an error if any variant fails validation'
    )
    parser.add_argument(
        '--summary',
        help='Output CSV with mutation file information (optional)'
    )

    args = parser.parse_args()

    print("="*80)
    print("Generate FoldX Mutation Files")
    print("="*80)

    # Generate mutation files
    df_mutations = create_mutation_files(
        args.variants,
        args.output,
        args.chain,
        args.pdb,
        args.strict
    )

    # Save summary if requested
    if args.summary:
        summary_file = Path(args.summary)
        df_mutations.to_csv(summary_file, index=False)
        print(f"✓ Saved mutation summary: {summary_file}")

    print("\n" + "="*80)
    print("COMPLETE")
    print("="*80)
    print(f"✓ Mutation files directory: {args.output}")
    print(f"✓ Total mutation files: {len(df_mutations)}")
    print("\nNext step:")
    print("  python scripts/run_foldx_buildmodel.py --structure <structure_Repair.pdb> --mutation-dir <mutation_files/>")


if __name__ == "__main__":
    main()
