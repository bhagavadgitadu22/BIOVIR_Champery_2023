import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow" / "scripts"


class UscgProcessingTests(unittest.TestCase):
    def test_best_hit_category_counts_and_summary(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            tbl = tmp / "hits.tbl"
            tbl.write_text(
                "# hmmsearch tblout\n"
                "gene1 - MarkerB - 1e-20 40.0 0.0 1e-20 40.0 0.0 1 1 1 1 1 1 1 1 desc\n"
                "gene1 - MarkerA - 1e-10 50.0 0.0 1e-10 50.0 0.0 1 1 1 1 1 1 1 1 desc\n"
                "gene2 - MarkerA - 1e-12 45.0 0.0 1e-12 45.0 0.0 1 1 1 1 1 1 1 1 desc\n"
                "gene3 - MarkerC - 1e-08 30.0 0.0 1e-08 30.0 0.0 1 1 1 1 1 1 1 1 desc\n"
            )
            hits = tmp / "best.tsv"
            subprocess.run([
                sys.executable, SCRIPTS / "select_best_uscg_hits.py",
                "--tblout", tbl, "--output", hits,
            ], check=True)
            with hits.open(newline="") as handle:
                selected = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(
                [(row["Gene"], row["Category"]) for row in selected],
                [("gene1", "MarkerA"), ("gene2", "MarkerA"), ("gene3", "MarkerC")],
            )

            coverm = tmp / "coverage.tsv"
            coverm.write_text("Contig\tSample\ngene1\t2\ngene2\t4\ngene3\t9\n")
            counts = tmp / "counts_per_category_uscg_sample.tsv"
            subprocess.run([
                sys.executable, SCRIPTS / "summarize_uscg_categories.py",
                "--hits", hits, "--coverage", coverm, "--output", counts,
            ], check=True)
            summary = tmp / "summary.tsv"
            subprocess.run([
                sys.executable, SCRIPTS / "summarize_uscg_abundance.py",
                "--output", summary, counts,
            ], check=True)
            with summary.open(newline="") as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(row["Observed_marker_categories"], "2")
            self.assertEqual(row["Duplicated_marker_categories"], "1")
            self.assertEqual(float(row["MedianUSCG"]), 7.5)


if __name__ == "__main__":
    unittest.main()
