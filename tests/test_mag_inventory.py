import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow" / "scripts" / "build_mag_inventory.py"


class MagInventoryTests(unittest.TestCase):
    def test_inventory_preserves_declared_order(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            bins = tmp / "bins"
            bins.mkdir()
            (bins / "MAG_B.fa").write_text(">b\nACGT\n")
            (bins / "MAG_A.fa").write_text(">a\nACGT\n")
            names = tmp / "names.txt"
            names.write_text("MAG_B\nMAG_A\n")
            output = tmp / "inventory.tsv"
            subprocess.run([
                sys.executable, SCRIPT, "--names", names, "--bins", bins,
                "--output", output,
            ], check=True)
            with output.open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([row["MAG"] for row in rows], ["MAG_B", "MAG_A"])

    def test_inventory_rejects_unlisted_fasta(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            bins = tmp / "bins"
            bins.mkdir()
            (bins / "MAG_A.fa").write_text(">a\nACGT\n")
            (bins / "MAG_B.fa").write_text(">b\nACGT\n")
            names = tmp / "names.txt"
            names.write_text("MAG_A\n")
            result = subprocess.run([
                sys.executable, SCRIPT, "--names", names, "--bins", bins,
                "--output", tmp / "inventory.tsv",
            ], capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("unexpected FASTAs", result.stderr)


if __name__ == "__main__":
    unittest.main()
