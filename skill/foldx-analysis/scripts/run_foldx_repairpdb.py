#!/usr/bin/env python3
"""
FoldX RepairPDB - Structure Preparation

Runs FoldX RepairPDB to optimize protein structure before BuildModel analysis.

Usage:
    python run_foldx_repairpdb.py --input structure.pdb --output structure_Repair.pdb

Author: FoldX Analysis Skill
"""

import argparse
import subprocess
import shutil
from pathlib import Path
import sys


sys.path.insert(0, str(Path(__file__).resolve().parent))
from foldx_io import find_foldx  # noqa: E402


def run_repairpdb(input_pdb, output_pdb=None, foldx_exe=None):
    """
    Run FoldX RepairPDB

    Args:
        input_pdb: Path to input PDB file
        output_pdb: Path to output repaired PDB (optional)
        foldx_exe: Path to FoldX executable (optional)

    Returns:
        Path to repaired PDB file
    """
    input_pdb = Path(input_pdb)

    if not input_pdb.exists():
        print(f"ERROR: Input PDB not found: {input_pdb}")
        sys.exit(1)

    # Find FoldX executable
    foldx_exe = find_foldx(foldx_exe)

    print(f"✓ Found FoldX: {foldx_exe}")
    print(f"✓ Input structure: {input_pdb}")

    # Create working directory
    work_dir = input_pdb.parent / "foldx_repair_work"
    work_dir.mkdir(exist_ok=True)

    # Copy input PDB to working directory
    work_pdb = work_dir / input_pdb.name
    shutil.copy(input_pdb, work_pdb)

    # FoldX RepairPDB command (official)
    cmd = [
        str(foldx_exe),
        '--command=RepairPDB',
        f'--pdb={input_pdb.name}'
    ]

    print(f"\nRunning FoldX RepairPDB...")
    print(f"Working directory: {work_dir}")

    try:
        result = subprocess.run(
            cmd,
            cwd=str(work_dir),
            capture_output=True,
            text=True,
            timeout=600  # 10 minute timeout
        )

        # Check for repaired structure
        repaired_pdb = work_dir / f"{input_pdb.stem}_Repair.pdb"

        if repaired_pdb.exists():
            print(f"✓ RepairPDB completed successfully")

            # Move to output location
            if output_pdb:
                output_pdb = Path(output_pdb)
                output_pdb.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(repaired_pdb, output_pdb)
                final_output = output_pdb
            else:
                # Move to same directory as input
                final_output = input_pdb.parent / repaired_pdb.name
                shutil.move(repaired_pdb, final_output)

            print(f"✓ Output: {final_output}")

            # Cleanup working directory
            shutil.rmtree(work_dir)

            return final_output
        else:
            print("ERROR: RepairPDB failed to produce output")
            print("\nStdout:")
            print(result.stdout)
            print("\nStderr:")
            print(result.stderr)
            sys.exit(1)

    except subprocess.TimeoutExpired:
        print("ERROR: RepairPDB timed out after 10 minutes")
        sys.exit(1)
    except Exception as e:
        print(f"ERROR: RepairPDB failed: {e}")
        sys.exit(1)


def main():
    parser = argparse.ArgumentParser(
        description='Run FoldX RepairPDB to optimize protein structure'
    )
    parser.add_argument(
        '--input',
        required=True,
        help='Input PDB file'
    )
    parser.add_argument(
        '--output',
        help='Output repaired PDB file (optional)'
    )
    parser.add_argument(
        '--foldx',
        help='Path to FoldX executable (optional)'
    )

    args = parser.parse_args()

    print("="*80)
    print("FoldX RepairPDB - Structure Preparation")
    print("="*80)

    repaired_pdb = run_repairpdb(
        args.input,
        args.output,
        args.foldx
    )

    print("\n" + "="*80)
    print("COMPLETE")
    print("="*80)
    print(f"✓ Repaired structure: {repaired_pdb}")
    print("\nNext step:")
    print("  python scripts/generate_foldx_mutations.py --variants <variants.csv>")


if __name__ == "__main__":
    main()
