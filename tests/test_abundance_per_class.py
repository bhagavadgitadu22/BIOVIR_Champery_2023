import csv
import importlib.util
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "workflow/scripts/abundance_per_class.py"
spec = importlib.util.spec_from_file_location("abundance_per_class", SCRIPT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class AbundancePerClassTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which("samtools"), "samtools required")
    def test_primary_read_counts_and_denominators(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            predictions = root / "predictions.tsv"
            predictions.write_text(
                "Sequence Name\t" + "\t".join(module.CLASSES) + "\n"
                "euk\t5\t0\t0\t0\t0\n"
                "prok\t0\t0\t0\t8\t0\n"
                "tie\t1\t1\t0\t0\t0\n"
                "uncovered\t0\t0\t0\t8\t0\n"
            )
            sam = root / "reads.sam"
            lines = ["@HD\tVN:1.6"] + [f"@SQ\tSN:{name}\tLN:100" for name in ("euk", "prok", "tie", "missing")]
            lines.append("@SQ\tSN:uncovered\tLN:250")
            for i, (name, flag) in enumerate([
                ("euk", 0), ("euk", 0), ("prok", 0), ("tie", 0),
                ("missing", 0), ("prok", 256), ("prok", 2048),
            ]):
                lines.append(f"r{i}\t{flag}\t{name}\t1\t60\t4M\t*\t0\t0\tACGT\tIIII")
            lines.append("unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII")
            sam.write_text("\n".join(lines) + "\n")
            bam = root / "reads.bam"
            subprocess.run(["samtools", "view", "-b", "-o", str(bam), str(sam)], check=True)
            output = root / "output.tsv"
            subprocess.run([sys.executable, str(SCRIPT), "--sample", "sample_A", "--bam", str(bam), "--predictions", str(predictions), "--output", str(output)], check=True)
            with output.open() as handle:
                rows = {r["Class"]: r for r in csv.DictReader(handle, delimiter="\t")}
            self.assertEqual(len(rows), 7)
            self.assertTrue(all(row["Sample"] == "sample_A" for row in rows.values()))
            self.assertEqual(rows["Eukaryote"]["Read_count"], "2")
            self.assertEqual(rows["Prokaryote"]["Read_count"], "1")
            self.assertEqual(rows["Unclassified"]["Read_count"], "2")
            self.assertEqual(list(rows["Eukaryote"]), ["Sample", "Class", "Number_of_contigs", "Total_bp", "Read_count", "Relative_abundance"])
            for label, contigs, bp in (
                ("Eukaryote", 1, 100), ("Prokaryote", 2, 350),
                ("Unclassified", 2, 200), ("Unmapped", 0, 0),
                ("Plasmid", 0, 0),
            ):
                self.assertEqual(rows[label]["Number_of_contigs"], str(contigs))
                self.assertEqual(rows[label]["Total_bp"], str(bp))
            self.assertAlmostEqual(float(rows["Eukaryote"]["Relative_abundance"]), 2 / 6)
            self.assertAlmostEqual(float(rows["Unclassified"]["Relative_abundance"]), 2 / 6)
            self.assertAlmostEqual(float(rows["Unmapped"]["Relative_abundance"]), 1 / 6)
            self.assertAlmostEqual(sum(float(r["Relative_abundance"]) for r in rows.values()), 1)

    def test_empty_denominator(self):
        self.assertEqual(module.fraction(0, 0), "NA")

    def test_invalid_predictions(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "predictions.tsv"
            header = "Sequence Name\t" + "\t".join(module.CLASSES) + "\n"
            for body in ("a\tnan\t0\t0\t0\t0\n", "a\t1\t0\t0\t0\t0\na\t1\t0\t0\t0\t0\n"):
                path.write_text(header + body)
                with self.assertRaises(ValueError):
                    module.read_predictions(path)


if __name__ == "__main__":
    unittest.main()
