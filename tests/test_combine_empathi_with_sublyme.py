"""Check annotation precedence and the merge/reformatter CLI boundary."""

import csv
import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPTS = Path(__file__).resolve().parents[1] / "workflow/scripts"
SCRIPT = SCRIPTS / "combine_empathi_with_sublyme.py"
spec = importlib.util.spec_from_file_location("merge_predictions", SCRIPT)
merge = importlib.util.module_from_spec(spec)
spec.loader.exec_module(merge)


class CombinePredictionsTests(unittest.TestCase):
    def test_annotation_semantics(self):
        cases = [
            ("unknown", "endolysin", "endolysin|lysis"),
            ("endolysin", "", ""),
            ("endolysin|unknown", "unknown", "unknown"),
            ("holin||holin|lysis|", "holin|lysin", "holin|lysis|lysin"),
            ("unknown|toxin|sir2", "val", "toxin|sir2|val|lysis|defense systems"),
            ("unknown_function|endolysin_like", "", "unknown function|endolysin like"),
            ("lysis_inhibitor|defense_systems|crispr", "", "lysis inhibitor|defense systems|crispr|lysis"),
            ("", "", ""),
            ("unknown", "Na", "unknown"),
            ("holin", "NA|nan|null|None", "holin|lysis"),
        ]
        for empathi, sublyme, expected in cases:
            with self.subTest(empathi=empathi, sublyme=sublyme):
                self.assertEqual(merge.merge_annotations(empathi, sublyme), expected)

    def test_duplicate_logging_left_join_and_reformatter(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            empathi, sublyme = root / "empathi.csv", root / "sublyme.csv"
            output, reformatted = root / "merged.csv", root / "reformatted.csv"
            empathi.write_text(',prediction\np2,unknown\np1,holin|endolysin\np3,toxin\np2,unknown\n')
            sublyme.write_text(',pred,lysin,endolysin,val\np1,holin,0,0,0\np2,endolysin,1,1,0\np2,lysin|endolysin,1,1,0\nextra,val,1,0,1\n')
            result = subprocess.run(
                [sys.executable, str(SCRIPT), '--empathi', str(empathi),
                 '--sublyme', str(sublyme), '--output', str(output)],
                capture_output=True, text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("Duplicate Sublyme protein ID 'p2': 2 rows", result.stderr)
            self.assertIn('Wrote 4 Empathi rows; 1 had no Sublyme match', result.stderr)
            with output.open(newline='') as handle:
                self.assertEqual(list(csv.reader(handle)), [
                    ['Protein', 'Annotation'], ['p2', 'endolysin|lysin|lysis'],
                    ['p1', 'holin|lysis'], ['p3', 'toxin|defense systems'],
                    ['p2', 'endolysin|lysin|lysis'],
                ])
            result = subprocess.run(
                [sys.executable, str(SCRIPTS / 'reformat_feature_annotations.py'),
                 '--input', str(output), '--output', str(reformatted)],
                capture_output=True, text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            with reformatted.open(newline='') as handle:
                rows = list(csv.reader(handle))
            self.assertEqual(rows[0], ['feature_type', 'locus_tag', 'Annotation'])
            self.assertEqual(rows[1], ['CDS', 'p2', 'endolysin|lysin|lysis'])

    def test_header_only_sublyme_and_invalid_rows(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            empathi, sublyme, output = (root / name for name in ('e.csv', 's.csv', 'out.csv'))
            empathi.write_text('Protein,Annotation\np1,holin\n')
            sublyme.write_text(',pred,lysin,endolysin,val\n')
            merge.combine(empathi, sublyme, output)
            self.assertIn('p1,holin|lysis', output.read_text())
            sublyme.write_text(',pred\n,holin\n')
            with self.assertRaisesRegex(ValueError, 'malformed prediction'):
                merge.combine(empathi, sublyme, output)


if __name__ == '__main__':
    unittest.main()
