import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow/scripts'))
from collect_eukaryotic_mag_taxonomy import collect


class EukaryoticTaxonomyTests(unittest.TestCase):
    def test_rank_support_dotted_ids_and_missing_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            summaries = p/'results/max_level_mags'
            summaries.mkdir(parents=True)
            names = ['Sample_metabat2_bin.1', 'Sample_metabat2_bin.10']
            inventory, quality, output = p/'inventory.tsv', p/'quality.tsv', p/'taxonomy.tsv'
            inventory.write_text('MAG\tFASTA\n' + ''.join(f'{n}\t/{n}.fa\n' for n in names))
            quality.write_text('Name\tEukCC_lineage\n' + ''.join(f'{n}\t1;2759\n' for n in names))
            for index, name in enumerate(names):
                (summaries/f'{name}-max-level.csv').write_text(
                    ',max_taxa,proportion_id\nsupergroup,Eukaryota,0.99\n'
                    f'genus,Genus{index},0.90\nspecies,Species{index},0.40\n')
            collect(p, inventory, quality, output)
            with output.open() as handle:
                rows = list(csv.DictReader(handle, delimiter='\t'))
            self.assertEqual([r['Name'] for r in rows], names)
            self.assertEqual(rows[0]['EukCC_lineage'], '1;2759')
            self.assertEqual(rows[1]['genus'], 'Genus1')
            self.assertEqual(rows[1]['species_proportion'], '0.40')
            (summaries/f'{names[0]}-max-level.csv').unlink()
            with self.assertRaisesRegex(FileNotFoundError, names[0]):
                collect(p, inventory, quality, output)

    def test_empty_eukaryotic_dataset(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            (p/'inventory.tsv').write_text('MAG\tFASTA\n')
            (p/'quality.tsv').write_text('Name\tEukCC_lineage\n')
            collect(p, p/'inventory.tsv', p/'quality.tsv', p/'output.tsv')
            self.assertEqual((p/'output.tsv').read_text(), 'Name\tEukCC_lineage\n')


if __name__ == '__main__':
    unittest.main()
