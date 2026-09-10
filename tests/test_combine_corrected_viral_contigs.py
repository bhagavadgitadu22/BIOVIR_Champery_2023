import csv
import importlib.util
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


SCRIPT = Path(__file__).parents[1] / "workflow" / "scripts" / "combine_corrected_viral_contigs.py"
SPEC = importlib.util.spec_from_file_location("combine_corrected_viral_contigs", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)
CORRECTION_SCRIPT = Path(__file__).parents[1] / "workflow" / "scripts" / "correct_phage_contigs.py"
CORRECTION_SPEC = importlib.util.spec_from_file_location("correct_phage_contigs", CORRECTION_SCRIPT)
CORRECTION = importlib.util.module_from_spec(CORRECTION_SPEC)
CORRECTION_SPEC.loader.exec_module(CORRECTION)


def write_report(path, identifiers, kind):
    fields = ("contig_id", "original_length", "corrected_length", "status")
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for identifier in identifiers:
            writer.writerow({
                "contig_id": identifier, "original_length": 4,
                "corrected_length": 4, "status": kind,
            })


class CombineCorrectedViralContigsTests(unittest.TestCase):
    def test_in_process_concatemer_and_dtr_algorithms_preserve_historical_logic(self):
        concatemer_record = SeqRecord(Seq("A" * 1000), id="concatemer", description="concatemer")
        concatemer_hits = [
            {"qstart": 1, "qend": 500, "sstart": 501, "send": 1000, "pident": 99.0, "length": 500},
            {"qstart": 501, "qend": 1000, "sstart": 1, "send": 500, "pident": 99.0, "length": 500},
        ]
        corrected, report = CORRECTION.correct_concatemer(concatemer_record, concatemer_hits, 95, 90, 90)
        self.assertEqual(len(corrected.seq), 500)
        self.assertEqual(report["status"], "corrected")
        self.assertEqual(report["num_copies"], 2)

        dtr_record = SeqRecord(Seq("A" * 1000), id="dtr", description="dtr")
        dtr_hits = [
            {"qstart": 1, "qend": 100, "sstart": 901, "send": 1000, "pident": 99.0, "length": 100},
        ]
        corrected, report = CORRECTION.correct_dtr(dtr_record, dtr_hits, 95, 20)
        self.assertEqual(len(corrected.seq), 900)
        self.assertEqual(report["status"], "corrected")
        self.assertEqual(report["three_prime_coords"], "901-1000")

    def test_concatemer_coverage_merges_overlapping_query_intervals(self):
        record = SeqRecord(Seq("A" * 1000), id="overlap", description="overlap")
        hits = [
            {"qstart": 1, "qend": 600, "sstart": 401, "send": 1000, "pident": 99.0, "length": 600},
            {"qstart": 401, "qend": 1000, "sstart": 1, "send": 600, "pident": 99.0, "length": 600},
        ]
        _, report = CORRECTION.correct_concatemer(record, hits, 95, 90, 90)
        self.assertEqual(report["unique_repeat_coverage_bp"], 1000)
        self.assertEqual(report["unique_repeat_coverage_ratio"], 1.0)

        duplicate_hits = [
            {"qstart": 1, "qend": 500, "sstart": 501, "send": 1000, "pident": 99.0, "length": 500},
            {"qstart": 1, "qend": 500, "sstart": 502, "send": 1001, "pident": 99.0, "length": 500},
        ]
        record = SeqRecord(Seq("A" * 1000), id="duplicate", description="duplicate")
        _, report = CORRECTION.correct_concatemer(record, duplicate_hits, 95, 90, 90)
        self.assertEqual(report["unique_repeat_coverage_bp"], 500)
        self.assertEqual(report["unique_repeat_coverage_ratio"], 0.5)
        self.assertEqual(report["status"], "below_threshold")

    def test_empty_sample_outputs_have_the_expected_report_schemas(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            outputs = SimpleNamespace(
                out_fasta=str(root / "empty.fa"),
                out_concatemer_report=str(root / "empty-c.csv"),
                out_dtr_report=str(root / "empty-d.csv"),
            )
            CORRECTION.publish_empty_outputs(outputs)
            self.assertEqual((root / "empty.fa").read_text(), "")
            self.assertEqual(MODULE.csv_rows(root / "empty-c.csv")[0], CORRECTION.CONCATEMER_FIELDS)
            self.assertEqual(MODULE.csv_rows(root / "empty-d.csv")[0], CORRECTION.DTR_FIELDS)

    def test_combines_in_declared_sample_and_contig_order_with_empty_shard(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fasta1, fasta2 = root / "one.fa", root / "two.fa"
            fasta1.write_text(">a\nAAAA\n>b\nCCCC\n")
            fasta2.write_text("")
            concatemer1, concatemer2 = root / "one-c.csv", root / "two-c.csv"
            dtr1, dtr2 = root / "one-d.csv", root / "two-d.csv"
            write_report(concatemer1, ["a", "b"], "concatemer")
            write_report(dtr1, ["a", "b"], "dtr")
            write_report(concatemer2, [], "concatemer")
            write_report(dtr2, [], "dtr")
            inputs = SimpleNamespace(
                corrected=[fasta1, fasta2],
                concatemer_reports=[concatemer1, concatemer2],
                dtr_reports=[dtr1, dtr2],
            )
            outputs = SimpleNamespace(
                corrected=root / "all.fa",
                concatemer_report=root / "all-c.csv",
                dtr_report=root / "all-d.csv",
            )
            MODULE.combine(inputs, outputs)
            self.assertEqual(MODULE.fasta_ids(outputs.corrected), ["a", "b"])
            self.assertEqual(MODULE.csv_rows(outputs.concatemer_report)[2], ["a", "b"])
            self.assertEqual(MODULE.csv_rows(outputs.dtr_report)[2], ["a", "b"])

    def test_rejects_report_mismatch_without_replacing_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fasta = root / "one.fa"
            fasta.write_text(">a\nAAAA\n")
            concatemer, dtr = root / "one-c.csv", root / "one-d.csv"
            write_report(concatemer, ["wrong"], "concatemer")
            write_report(dtr, ["a"], "dtr")
            outputs = SimpleNamespace(
                corrected=root / "all.fa",
                concatemer_report=root / "all-c.csv",
                dtr_report=root / "all-d.csv",
            )
            outputs.corrected.write_text("existing")
            inputs = SimpleNamespace(
                corrected=[fasta], concatemer_reports=[concatemer], dtr_reports=[dtr],
            )
            with self.assertRaisesRegex(ValueError, "ID or order mismatch"):
                MODULE.combine(inputs, outputs)
            self.assertEqual(outputs.corrected.read_text(), "existing")
            self.assertFalse(outputs.concatemer_report.exists())
            self.assertFalse(outputs.dtr_report.exists())


if __name__ == "__main__":
    unittest.main()
