#!/usr/bin/env python3
"""
Shared FoldX I/O helpers used by the foldx-analysis scripts.

- read_fxout(): reads FoldX 5.x .fxout tables. These files start with a
  multi-line banner ("FoldX 5.1 (2011)", "PDB file analysed", "Output type"),
  and the real column header is the first line that starts with "Pdb\t".
- read_pdb_residues(): (chain, residue number) -> one-letter amino acid, taken from CA atoms.
- parse_mutation(): "GA177A" -> ("G", "A", "177", "A").
- check_wild_type(): confirms the residue in the structure matches the expected wild type.
- find_foldx(): locates the FoldX executable (--foldx > $FOLDX > PATH > known locations).
"""

from pathlib import Path
import io
import os
import re
import shutil
import sys

import pandas as pd

# Checked only after --foldx, $FOLDX and PATH, so an explicit choice always wins.
KNOWN_FOLDX_LOCATIONS = [
    "/Applications/YASARA.app/Contents/yasara/plg/foldx",  # macOS YASARA plugin
    "/usr/local/bin/foldx",
    "/usr/bin/foldx",
]


def find_foldx(explicit=None):
    """Return the FoldX executable as a Path, or exit with a message.

    Priority: explicit path (--foldx) > $FOLDX > 'foldx'/'foldx5' on PATH > known locations.
    An explicit path or $FOLDX that does not exist is an error, not a silent fallback.
    """
    for label, value in (("--foldx", explicit), ("$FOLDX", os.environ.get("FOLDX"))):
        if value:
            p = Path(value).expanduser()
            if p.is_file():
                return p.resolve()
            sys.exit(f"ERROR: FoldX path given by {label} does not exist: {p}")
    for name in ("foldx", "foldx5", "foldx_5"):
        hit = shutil.which(name)
        if hit:
            return Path(hit).resolve()
    for loc in KNOWN_FOLDX_LOCATIONS:
        if Path(loc).is_file():
            return Path(loc)
    sys.exit("ERROR: FoldX executable not found. Pass --foldx /path/to/foldx or "
             "export FOLDX=/path/to/foldx")

# Standard residues plus the residue names FoldX writes for histidine
# tautomers (H1S, H2S) and phosphorylated residues.
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "H1S": "H", "H2S": "H", "HID": "H", "HIE": "H", "HIP": "H",
    "SEP": "S", "TPO": "T", "PTR": "Y", "MSE": "M",
}
VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")

# Chain IDs must be letters. If digits were allowed, a code with no chain, such as
# 'G177A', would be silently misread as chain '1', position 77.
_MUT_RE = re.compile(r"^([A-Z])([A-Za-z])(-?\d+[A-Za-z]?)([A-Z])$")


def read_fxout(path):
    """Read a FoldX .fxout table, skipping the banner lines that come before the 'Pdb' header.

    Raises ValueError if no 'Pdb' header line is found.
    """
    path = Path(path)
    lines = path.read_text().splitlines()
    start = next((i for i, l in enumerate(lines) if l.startswith("Pdb\t")), None)
    if start is None:
        raise ValueError(f"No 'Pdb' header line found in {path.name}")
    body = "\n".join(l for l in lines[start:] if l.strip())
    df = pd.read_csv(io.StringIO(body), sep="\t")
    # FoldX ends each line with a tab, which pandas reads as empty 'Unnamed: n' columns.
    df = df.loc[:, [c for c in df.columns if not str(c).startswith("Unnamed")]]
    df.columns = [str(c).strip() for c in df.columns]
    return df


def read_pdb_residues(pdb_path):
    """Return {(chain, resnum_str): one_letter} built from CA atoms (first model only)."""
    residues = {}
    with open(pdb_path) as fh:
        for line in fh:
            rec = line[:6]
            if rec.startswith("ENDMDL"):
                break
            if rec not in ("ATOM  ", "HETATM"):
                continue
            if line[12:16].strip() != "CA":
                continue
            resname = line[17:20].strip()
            chain = line[21].strip() or " "
            resnum = (line[22:26].strip() + line[26].strip())
            if resname in THREE_TO_ONE:
                residues.setdefault((chain, resnum), THREE_TO_ONE[resname])
    return residues


def parse_mutation(code):
    """Parse one FoldX mutation code such as 'GA177A' (WT, chain, position, mutant)."""
    code = code.strip().rstrip(";")
    m = _MUT_RE.match(code)
    if not m:
        raise ValueError(f"Not a FoldX mutation code: {code!r}")
    return m.group(1), m.group(2), m.group(3), m.group(4)


def read_individual_list(path):
    """Return a list of mutation sets (each a list of codes) from individual_list.txt."""
    sets = []
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        sets.append([c.strip() for c in line.rstrip(";").split(",") if c.strip()])
    return sets


def check_wild_type(residues, wt, chain, position):
    """Return (ok, observed). observed is None if the residue is absent from the structure."""
    observed = residues.get((chain, str(position)))
    return observed == wt, observed
