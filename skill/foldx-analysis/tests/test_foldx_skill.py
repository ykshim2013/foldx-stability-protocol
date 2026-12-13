#!/usr/bin/env python3
"""
Unit and regression tests for the foldx-analysis skill (no FoldX binary needed).

Fixtures are the real FoldX 5.1 outputs for 3 SCN1A variants (G177A, A104D, A104V;
5 runs each). The reference values come from a separate parser written for
that project (foldx_ddg_summary_5runs.tsv, rounded to 3 decimals; its ddG_std is
the sample SD).

Run:  python3 -m unittest discover -s ~/.claude/skills/foldx-analysis/tests -v
"""

import shutil
import statistics
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parent / "scripts"
FIX = HERE / "fixtures"
sys.path.insert(0, str(SCRIPTS))

from foldx_io import read_fxout, read_pdb_residues, check_wild_type, parse_mutation  # noqa: E402
from parse_foldx_results import parse_work_dir, parse_foldx_results  # noqa: E402

ROUND_TOL = 0.0005 + 1e-9  # the reference values are rounded to 3 decimals

TINY_PDB = (
    "ATOM      1  N   GLY A 177      11.104  13.207   2.100  1.00  0.00           N\n"
    "ATOM      2  CA  GLY A 177      12.560  13.207   2.100  1.00  0.00           C\n"
    "ATOM      3  CA  ALA A 104      14.000  13.000   2.000  1.00  0.00           C\n"
    "ATOM      4  CA  H1S B  10      15.000  13.000   2.000  1.00  0.00           C\n"
    "ENDMDL\n"
    "ATOM      5  CA  TRP A 300      16.000  13.000   2.000  1.00  0.00           C\n"
)


class TestReadFxout(unittest.TestCase):
    def test_banner_skipped_and_no_unnamed_columns(self):
        f = next((FIX / "buildmodel/work_mutation_0001_G177A").glob("Dif_*.fxout"))
        df = read_fxout(f)
        self.assertEqual(df.columns[0], "Pdb")
        self.assertIn("total energy", df.columns)
        self.assertFalse(any(c.startswith("Unnamed") for c in df.columns))
        self.assertEqual(len(df), 5)
        self.assertNotIn("SD", df.columns)  # Dif has no SD column

    def test_plain_read_csv_fails_on_real_file(self):
        """Documents the original bug: reading from line 1 fails on FoldX 5.1 output."""
        f = next((FIX / "buildmodel/work_mutation_0001_G177A").glob("Dif_*.fxout"))
        with self.assertRaises(Exception):
            pd.read_csv(f, sep="\t")

    def test_no_header_raises(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "bad.fxout"
            p.write_text("FoldX 5.1\nno table here\n")
            with self.assertRaises(ValueError):
                read_fxout(p)


class TestParseWorkDir(unittest.TestCase):
    def setUp(self):
        self.ref = pd.read_csv(FIX / "scn1a_reference_subset.tsv", sep="\t").set_index("Variant")

    def test_values_match_independent_reference(self):
        for d in sorted((FIX / "buildmodel").glob("work_mutation_*")):
            (r,) = parse_work_dir(d)
            var = r["mutation_id"]
            self.assertEqual(r["status"], "success", d)
            # individual_list gives 'GA177A'; the reference uses 'G177A'
            key = var[0] + var[2:]
            ref = self.ref.loc[key]
            self.assertEqual(r["n_runs"], ref["N_Runs"])
            self.assertAlmostEqual(r["ddg"], ref["ddG_mean"], delta=ROUND_TOL)
            self.assertAlmostEqual(r["ddg_median"], ref["ddG_median"], delta=ROUND_TOL)
            self.assertAlmostEqual(r["sd_sample"], ref["ddG_std"], delta=ROUND_TOL)

    def test_ddg_is_mean_not_first_run(self):
        (r,) = parse_work_dir(FIX / "buildmodel/work_mutation_0001_G177A")
        self.assertAlmostEqual(r["ddg"], 3.9122, places=4)          # Average file
        self.assertNotAlmostEqual(r["ddg"], 3.89037, places=4)      # run 1 (old bug)
        self.assertLessEqual(abs(r["ddg_runs_mean"] - r["ddg"]), 1e-3)

    def test_foldx_sd_is_population_sd(self):
        for d in sorted((FIX / "buildmodel").glob("work_mutation_*")):
            dif = read_fxout(next(d.glob("Dif_*.fxout")))
            runs = list(dif["total energy"])
            (r,) = parse_work_dir(d)
            self.assertAlmostEqual(r["sd_foldx"], statistics.pstdev(runs), places=4)
            self.assertAlmostEqual(r["sd_sample"], statistics.stdev(runs), places=9)

    def test_energy_terms_present(self):
        (r,) = parse_work_dir(FIX / "buildmodel/work_mutation_0001_G177A")
        for k in ("avg_Van_der_Waals", "avg_Solvation_Hydrophobic", "avg_Backbone_Hbond"):
            self.assertIn(k, r)

    def test_missing_files_marked_failed(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td) / "work_mutation_0009_X1Y"
            d.mkdir()
            (r,) = parse_work_dir(d)
            self.assertEqual(r["status"], "failed")

    def test_inconsistent_average_detected(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td) / "work_mutation_0001_G177A"
            shutil.copytree(FIX / "buildmodel/work_mutation_0001_G177A", d)
            avg = next(d.glob("Average_*.fxout"))
            avg.write_text(avg.read_text().replace("3.9122", "4.9122"))
            (r,) = parse_work_dir(d)
            self.assertEqual(r["status"], "inconsistent")

    def test_two_mutation_sets_in_one_dir(self):
        """BuildModel with 2 lines in individual_list writes _1_* and _2_* rows."""
        with tempfile.TemporaryDirectory() as td:
            d = Path(td) / "work_mutation_0001_multi"
            src = FIX / "buildmodel/work_mutation_0001_G177A"
            shutil.copytree(src, d)
            (d / "individual_list.txt").write_text("GA177A;\nGA177V;\n")
            for name in ("Dif", "Average"):
                f = next(d.glob(f"{name}_*.fxout"))
                lines = f.read_text().splitlines()
                hdr = next(i for i, l in enumerate(lines) if l.startswith("Pdb\t"))
                extra = [l.replace("_Repair_1", "_Repair_2") for l in lines[hdr + 1:] if l.strip()]
                f.write_text("\n".join(lines + extra) + "\n")
            res = parse_work_dir(d)
            self.assertEqual([r["mutation_id"] for r in res], ["GA177A", "GA177V"])
            self.assertTrue(all(r["status"] == "success" and r["n_runs"] == 5 for r in res))

    def test_directory_level_parse(self):
        df = parse_foldx_results(FIX / "buildmodel")
        self.assertEqual(len(df), 3)
        self.assertTrue((df["status"] == "success").all())
        self.assertEqual(sorted(df["position"].tolist()), [104, 104, 177])
        self.assertTrue((df["chain"] == "A").all())


class TestWildTypeCheck(unittest.TestCase):
    def setUp(self):
        self.td = tempfile.TemporaryDirectory()
        self.pdb = Path(self.td.name) / "tiny.pdb"
        self.pdb.write_text(TINY_PDB)
        self.res = read_pdb_residues(self.pdb)

    def tearDown(self):
        self.td.cleanup()

    def test_residue_map(self):
        self.assertEqual(self.res[("A", "177")], "G")
        self.assertEqual(self.res[("B", "10")], "H")            # FoldX H1S is histidine
        self.assertNotIn(("A", "300"), self.res)                # only the first model is read

    def test_check(self):
        self.assertEqual(check_wild_type(self.res, "G", "A", 177), (True, "G"))
        self.assertEqual(check_wild_type(self.res, "R", "A", 177), (False, "G"))
        self.assertEqual(check_wild_type(self.res, "R", "A", 999), (False, None))

    def test_parse_mutation(self):
        self.assertEqual(parse_mutation("GA177A;"), ("G", "A", "177", "A"))
        with self.assertRaises(ValueError):
            parse_mutation("G177A")  # chain is missing

    def test_generator_excludes_mismatches(self):
        csv = Path(self.td.name) / "v.csv"
        csv.write_text("wt_aa,position,mut_aa\nG,177,A\nR,177,Q\nA,999,V\nA,104,A\nA,104,Z\n")
        out = Path(self.td.name) / "muts"
        p = subprocess.run([sys.executable, str(SCRIPTS / "generate_foldx_mutations.py"),
                            "--variants", str(csv), "--output", str(out), "--pdb", str(self.pdb)],
                           capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
        files = sorted(f.name for f in out.glob("mutation_*.txt"))
        self.assertEqual(files, ["mutation_0000_G177A.txt"])
        self.assertEqual((out / files[0]).read_text(), "GA177A;\n")
        rep = pd.read_csv(out / "wt_check_report.csv")
        self.assertEqual(sorted(rep["problem"]), sorted([
            "WT mismatch", "residue absent from structure",
            "synonymous (wt == mut)", "invalid amino acid code"]))

    def test_generator_strict_exits(self):
        csv = Path(self.td.name) / "v.csv"
        csv.write_text("wt_aa,position,mut_aa\nR,177,Q\n")
        p = subprocess.run([sys.executable, str(SCRIPTS / "generate_foldx_mutations.py"),
                            "--variants", str(csv), "--output", str(Path(self.td.name) / "m"),
                            "--pdb", str(self.pdb), "--strict"], capture_output=True, text=True)
        self.assertEqual(p.returncode, 2)


class TestFindFoldx(unittest.TestCase):
    """--foldx > $FOLDX > PATH > known locations; a bad explicit path is an error."""

    def setUp(self):
        import os
        self.os = os
        self.td = tempfile.TemporaryDirectory()
        self.fake = Path(self.td.name) / "foldx_custom"
        self.fake.write_text("#!/bin/sh\n")
        self.fake.chmod(0o755)
        self.saved = os.environ.get("FOLDX")

    def tearDown(self):
        if self.saved is None:
            self.os.environ.pop("FOLDX", None)
        else:
            self.os.environ["FOLDX"] = self.saved
        self.td.cleanup()

    def test_explicit_wins_over_env(self):
        from foldx_io import find_foldx
        self.os.environ["FOLDX"] = "/nonexistent/foldx"
        self.assertEqual(find_foldx(str(self.fake)), self.fake.resolve())

    def test_env_used_when_no_explicit(self):
        from foldx_io import find_foldx
        self.os.environ["FOLDX"] = str(self.fake)
        self.assertEqual(find_foldx(), self.fake.resolve())

    def test_missing_env_path_is_error(self):
        from foldx_io import find_foldx
        self.os.environ["FOLDX"] = "/nonexistent/foldx"
        with self.assertRaises(SystemExit):
            find_foldx()


if __name__ == "__main__":
    unittest.main(verbosity=2)
