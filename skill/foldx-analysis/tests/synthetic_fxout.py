"""
Writes BuildModel-style result directories in the exact FoldX 5.1 file layout
(8-line banner, `Pdb` header line, Dif/Average/individual_list) for unit tests.

The NUMBERS ARE SYNTHETIC test inputs chosen to make the expected statistics
easy to check by hand. They are not FoldX predictions for any protein.
"""

import statistics
from pathlib import Path

BANNER = (
    "FoldX 5.1 (2011)\n"
    "by the FoldX Consortium \n"
    "Jesper Borg, Frederic Rousseau, Joost Schymkowitz,\n"
    "Luis Serrano and Francois Stricher\n"
    "------------------------------------------------------\n"
    "\n"
    "PDB file analysed: batch\n"
    "Output type: BuildModel\n"
)

ENERGY_TERMS = [
    "Backbone Hbond", "Sidechain Hbond", "Van der Waals", "Electrostatics",
    "Solvation Polar", "Solvation Hydrophobic", "Van der Waals clashes",
    "entropy sidechain", "entropy mainchain", "sloop_entropy", "mloop_entropy",
    "cis_bond", "torsional clash", "backbone clash", "helix dipole", "water bridge",
    "disulfide", "electrostatic kon", "partial covalent bonds", "energy Ionisation",
    "Entropy Complex",
]


def _fmt(x):
    return f"{x:.6g}"


def write_buildmodel_dir(d, sets, pdb_stem="protein_Repair"):
    """Create one BuildModel work directory.

    sets: list of (mutation_code, [per-run total energies]), e.g.
          [("GA10A", [1.0, 1.5, 2.0, 2.5, 3.0])]
    Each energy term in a run is set to (total energy / 10) so every column is numeric.
    """
    d = Path(d)
    d.mkdir(parents=True, exist_ok=True)
    (d / "individual_list.txt").write_text("".join(f"{code};\n" for code, _ in sets))

    dif = [BANNER + "Pdb\ttotal energy\t" + "\t".join(ENERGY_TERMS)]
    avg = [BANNER + "Pdb\tSD\ttotal energy\t" + "\t".join(ENERGY_TERMS)]
    for s_idx, (_, runs) in enumerate(sets, start=1):
        for r_idx, e in enumerate(runs):
            terms = [e / 10] * len(ENERGY_TERMS)
            dif.append("\t".join([f"{pdb_stem}_{s_idx}_{r_idx}.pdb", _fmt(e)] + [_fmt(t) for t in terms]))
        mean = statistics.fmean(runs)
        avg.append("\t".join([f"{pdb_stem}_{s_idx}", _fmt(statistics.pstdev(runs)), _fmt(mean)]
                             + [_fmt(mean / 10)] * len(ENERGY_TERMS)))
    (d / f"Dif_{pdb_stem}.fxout").write_text("\n".join(dif) + "\n")
    (d / f"Average_{pdb_stem}.fxout").write_text("\n".join(avg) + "\n")
    return d
