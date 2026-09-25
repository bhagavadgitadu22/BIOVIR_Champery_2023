import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow/scripts'))
from collect_prokaryotic_mag_taxonomy import collect


class ProkaryoticTaxonomyTests(unittest.TestCase):
    def test_summaries_preserve_ids_details_and_missing_representatives(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inventory = root / 'inventory.tsv'
            inventory.write_text('MAG\tFASTA\nS_bin.1\t/a\nS_bin.2\t/b\nS_bin.3\t/c\n')
            (root / 'gtdbtk.bac120.summary.tsv').write_text(
                'user_genome\tclassification\tclassification_method\twarnings\n'
                'S_bin.1\td__Bacteria;p__Bacillota\tANI\tN/A\n'
                'other\td__Bacteria\tANI\tN/A\n')
            output = root / 'taxonomy.tsv'
            collect(root, inventory, output)
            with output.open() as handle:
                rows = list(csv.DictReader(handle, delimiter='\t'))
            self.assertEqual([r['Name'] for r in rows], ['S_bin.1', 'S_bin.2', 'S_bin.3'])
            self.assertEqual(rows[0]['classification_method'], 'ANI')
            self.assertEqual(rows[1]['Taxonomy_status'], 'Not_in_summary')
            arc = root / 'gtdbtk.ar53.summary.tsv'
            arc.write_text('user_genome\tclassification\twarnings\nS_bin.2\tUnclassified Archaea\tInsufficient markers\n')
            collect(root, inventory, output)
            with output.open() as handle:
                rows = list(csv.DictReader(handle, delimiter='\t'))
            self.assertEqual(rows[1]['Marker_set'], 'ar53')
            self.assertEqual(rows[1]['warnings'], 'Insufficient markers')
            self.assertEqual(rows[1]['Taxonomy'], 'Unclassified Archaea')
            arc.write_text('user_genome\tclassification\nS_bin.1\td__Archaea\n')
            with self.assertRaisesRegex(ValueError, 'Duplicate'):
                collect(root, inventory, output)


if __name__ == '__main__':
    unittest.main()
