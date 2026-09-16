import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow" / "scripts" / "build_mag_inventory.py"


class MagInventoryTests(unittest.TestCase):
    def run_inventory(self, tmp, filenames):
        bins = tmp / "bins"
        bins.mkdir()
        for filename in filenames:
            (bins / filename).write_text(">contig\nACGT\n")
        output = tmp / "inventory.tsv"
        result = subprocess.run([
            sys.executable, SCRIPT, "--bins", bins, "--output", output,
        ], capture_output=True, text=True)
        return result, output

    def test_inventory_uses_fastas_without_names_file(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            result, output = self.run_inventory(
                tmp, ["MAG_B.fa", "MAG_A.fna", "MAG_C.fasta", ".snakemake_timestamp"]
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            with output.open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([row["MAG"] for row in rows], ["MAG_A", "MAG_B", "MAG_C"])
            self.assertEqual(rows[0]["FASTA"], str(tmp / "bins" / "MAG_A.fna"))

    def test_inventory_rejects_ambiguous_ids(self):
        with tempfile.TemporaryDirectory() as directory:
            result, output = self.run_inventory(Path(directory), ["MAG_A.fa", "MAG_A.fna"])
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Duplicate representative MAG names", result.stderr)
            self.assertFalse(output.exists())

    def test_inventory_rejects_empty_directory(self):
        with tempfile.TemporaryDirectory() as directory:
            result, _ = self.run_inventory(Path(directory), [])
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("No representative MAG FASTAs", result.stderr)

    def test_inventory_rejects_unsafe_ids(self):
        with tempfile.TemporaryDirectory() as directory:
            result, _ = self.run_inventory(Path(directory), ["MAG A.fa"])
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Unsafe representative MAG names", result.stderr)


if __name__ == "__main__":
    unittest.main()
