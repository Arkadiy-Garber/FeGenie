"""Behavior agreed between academic and MAB FeGenie during reconciliation."""
import importlib.util
import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("fegenie_reconciled", ROOT / "FeGenie.py")
fegenie = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fegenie)


class CleanupTests(unittest.TestCase):
    def test_default_cleanup_preserves_reports_and_unrelated_files(self):
        with tempfile.TemporaryDirectory(prefix="FeGenie output ") as directory:
            directory = Path(directory)
            intermediate = {"GeoThermin.csv", "FinalSummary.csv", "FinalSummary-dereplicated-clustered.csv",
                            "FinalSummary-dereplicated-clustered-blast.csv", "iron_oxidation-summary.csv",
                            "sample.fna-geobacter.blast", "sample.fna-thermincola.blast"}
            retained = {"FeGenie-geneSummary.csv", "FeGenie-geneSummary-clusters.csv", "FeGenie-heatmap-data.csv",
                        "FeGenie-average-heatmap-data.csv", "FeGenie-1-heatmap-data.csv",
                        "FinalSummary-dereplicated-clustered-blast-filtered.csv",
                        "my-summary-notes.txt", "unrelated.blast", "other.fna-geobacter.blast"}
            for name in intermediate | retained:
                (directory / name).write_text("keep original contents\n")
            for name in ("ORF_calls", "HMM_results"):
                (directory / name).mkdir()
                (directory / name / "test.txt").write_text("preserve\n")
            fegenie.clean_preprocessing_files(str(directory), ["iron_oxidation"], ["sample.fna"])
            self.assertFalse(any((directory / name).exists() for name in intermediate))
            self.assertTrue(all((directory / name).read_text() == "keep original contents\n" for name in retained))
            self.assertEqual("preserve\n", (directory / "ORF_calls/test.txt").read_text())
            self.assertEqual("preserve\n", (directory / "HMM_results/test.txt").read_text())

    def test_debug_option_retains_preprocessing_files(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "FinalSummary.csv"
            path.write_text("debugging evidence\n")
            fegenie.clean_preprocessing_files(directory, [], [], keep=True)
            self.assertEqual("debugging evidence\n", path.read_text())

    def test_missing_intermediates_are_harmless(self):
        with tempfile.TemporaryDirectory() as directory:
            fegenie.clean_preprocessing_files(directory, ["iron_oxidation"], ["sample.fna"])
            self.assertEqual([], list(Path(directory).iterdir()))


class HeatmapTests(unittest.TestCase):
    def test_reused_results_keep_raw_and_normalized_columns_aligned(self):
        for normalize, expected in [(False, ["2", "1"]), (True, ["100.0", "50.0"])]:
            with self.subTest(normalize=normalize), tempfile.TemporaryDirectory() as directory:
                directory = Path(directory)
                inputs = directory / "input"
                inputs.mkdir()
                for name in ("a.faa", "b.faa"):
                    (inputs / name).write_text(">contig_1\nMCASCHAAAA\n>contig_2\nMACASCHAAA\n")
                output = directory / "output"
                output.mkdir()
                with (output / "FeGenie-geneSummary-clusters.csv").open("w") as table:
                    table.write("category,genome/assembly,orf,HMM\n")
                    table.write("iron_storage,a.faa,contig_1,PF00210-Ferritin_like_domain\n")
                    table.write("iron_storage,a.faa,contig_2,PF00210-Ferritin_like_domain\n")
                    table.write("iron_storage,b.faa,contig_1,PF00210-Ferritin_like_domain\n")
                command = [sys.executable, str(ROOT / "FeGenie.py"), "-bin_dir", str(inputs),
                           "-bin_ext", "faa", "-out", str(output), "--orfs", "--skip", "--nohup"]
                if normalize:
                    command += ["--norm", "-inflation", "100"]
                env = dict(os.environ, iron_hmms=str(ROOT / "hmms/iron"))
                result = subprocess.run(command, env=env, cwd=directory, text=True, capture_output=True)
                self.assertEqual(0, result.returncode, result.stderr)
                with (output / "FeGenie-heatmap-data.csv").open() as table:
                    rows = list(csv.reader(table))
                self.assertEqual(["X", "a.faa", "b.faa"], rows[0])
                self.assertTrue(all(len(row) == 3 for row in rows))
                self.assertEqual(expected, dict((row[0], row[1:]) for row in rows[1:])["iron_storage"])


if __name__ == "__main__":
    unittest.main()
