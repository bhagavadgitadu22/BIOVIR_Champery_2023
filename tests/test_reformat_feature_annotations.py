"""Exercise the converter CLI with the annotation formats used by the workflow."""

import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / 'workflow/scripts/reformat_feature_annotations.py'


class ReformatFeatureAnnotationsTests(unittest.TestCase):
    def convert(self, content, suffix='.tsv', *args):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / ('input' + suffix)
            output = Path(directory) / 'output.csv'
            source.write_text(content)
            result = subprocess.run(
                [sys.executable, str(SCRIPT), '--input', str(source),
                 '--output', str(output), *args], capture_output=True, text=True,
            )
            rows = None
            if output.exists():
                with output.open(newline="") as handle:
                    rows = list(csv.reader(handle))
            return result, rows

    def test_defensefinder_ids_and_existing_metadata(self):
        result, rows = self.convert(
            'hit_id\tlocus_tag\tfeature_type\tannotation\n'
            'protein_1\told\tgene\tvalue, with comma\n'
            '\told\tgene\tmissing ID\n', '.tsv', '--id-column', 'hit_id',
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(rows, [
            ['feature_type', 'locus_tag', 'annotation'],
            ['CDS', 'protein_1', 'value, with comma'],
        ])
        self.assertIn('skipped 1 rows', result.stderr)

    def test_header_only_no_hits(self):
        result, rows = self.convert('hit_id\tsys_id\n', '.tsv', '--id-column', 'hit_id')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(rows, [['feature_type', 'locus_tag', 'sys_id']])

    def test_csv_auto_detection(self):
        result, rows = self.convert('protein_id,annotation\np1,"a,b"\n', '.csv')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(rows[1], ['CDS', 'p1', 'a,b'])

    def test_missing_id_reports_input_and_columns(self):
        result, rows = self.convert('wrong\tsys_id\np1\ts1\n', '.tsv', '--id-column', 'hit_id')
        self.assertNotEqual(result.returncode, 0)
        self.assertIsNone(rows)
        self.assertIn('Feature annotation conversion failed', result.stderr)
        self.assertIn("ID column 'hit_id' is absent", result.stderr)
        self.assertIn('input.tsv', result.stderr)
        self.assertIn('wrong', result.stderr)


if __name__ == '__main__':
    unittest.main()
