import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow/scripts'))
from collect_eukaryotic_mag_taxonomy import collect, FIELDS, read_assignments, read_tree


class EukaryoticTaxonomyTests(unittest.TestCase):
    def setup_reports(self, p, assignments):
        (p/'inventory.tsv').write_text('MAG\tFASTA\nMAG.1\t/mag.fa\n')
        (p/'quality.tsv').write_text('Name\tEukCC_lineage\nMAG.1\t1;2759\n')
        (p/'reference_taxonomy.tsv').write_text(
            '100\t10\t0\tno rank\t1\troot\n'
            '100\t10\t0\tsuperkingdom\t2759\t  Eukaryota\n'
            '90\t9\t0\tgenus\t10\t    Genus\n'
            '70\t7\t7\tspecies\t11\t      Species A\n'
            '20\t2\t2\tspecies\t12\t      Species B\n'
            '10\t1\t1\tgenus\t20\t    Other genus\n')
        (p/'MAG.1').mkdir()
        (p/'MAG.1/taxonomy_tax_per_pred.tsv').write_text(''.join(
            f'p{i}\t{taxid}\tno rank\tname\t1;2759\n' for i, taxid in enumerate(assignments)))
        (p/'MAG.1/taxonomy_tax_per_contig.tsv').write_text(
            'c1\t11\tspecies\tSpecies A\t3\t3\t3\t1\t1;2759;10;11\n'
            'c2\t20\tgenus\tOther genus\t1\t1\t1\t1\t1;2759;20\n'
            'c3\t2759\tsuperkingdom\tEukaryota\n')

    def run_collect(self, p):
        collect(p, p/'inventory.tsv', p/'quality.tsv', p/'out.tsv')
        with (p/'out.tsv').open() as handle:
            return list(csv.DictReader(handle, delimiter='\t'))

    def test_deepest_supported_ancestor_and_conflicts(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            self.setup_reports(p, [11]*7 + [12]*2 + [20, 0])
            row = self.run_collect(p)[0]
            self.assertEqual(row['Taxid'], '10')
            self.assertEqual(row['Supporting_fraction'], '0.9')
            self.assertEqual(row['Total_proteins'], '11')
            self.assertEqual(row['Classified_proteins'], '10')
            self.assertEqual(row['Conflicting_contigs'], '1')
            self.assertEqual(row['EukCC_lineage'], '1;2759')
            self.assertEqual(row['Taxonomy'], 'root;Eukaryota;Genus')
            (p/'MAG.1/taxonomy_tax_per_pred.tsv').unlink()
            with self.assertRaises(FileNotFoundError):
                self.run_collect(p)

    def test_broad_votes_do_not_support_species(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            self.setup_reports(p, [11]*7 + [10]*3)
            self.assertEqual(self.run_collect(p)[0]['Taxid'], '10')

    def test_species_at_threshold_and_dotted_mag_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            self.setup_reports(p, [11]*8 + [12]*2)
            import shutil
            shutil.copytree(p/'MAG.1', p/'MAG.10')
            (p/'inventory.tsv').write_text('MAG\tFASTA\nMAG.1\t/a.fa\nMAG.10\t/b.fa\n')
            rows = self.run_collect(p)
            self.assertEqual([row['Name'] for row in rows], ['MAG.1', 'MAG.10'])
            self.assertEqual([row['Taxid'] for row in rows], ['11', '11'])
            self.assertEqual(rows[0]['Supporting_fraction'], '0.8')

    def test_invalid_majority(self):
        for majority in (0.5, 1.1):
            with self.assertRaisesRegex(ValueError, 'majority'):
                collect('.', 'missing', 'missing', 'missing', majority)

    def test_zero_proteins_and_unclassified(self):
        for assignments in ([], [0, 0]):
            with tempfile.TemporaryDirectory() as tmp:
                p = Path(tmp)
                self.setup_reports(p, assignments)
                row = self.run_collect(p)[0]
                self.assertEqual(row['Taxonomy_status'], 'Unclassified')
                self.assertEqual(row['Supporting_fraction'], '0')

    def test_missing_taxon_is_recovered_from_numeric_lineage(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            self.setup_reports(p, [])
            (p/'MAG.1/taxonomy_tax_per_pred.tsv').write_text(
                'p1\t337465\tspecies\tMissing species\t1;2759;10;337465\n')
            (p/'MAG.1/taxonomy_tax_per_contig.tsv').write_text(
                'c1\t337465\tspecies\tMissing species\t1;2759;10;337465\n')
            row = self.run_collect(p)[0]
            self.assertEqual(row['Taxid'], '337465')
            self.assertEqual(row['Assigned_rank'], 'species')
            self.assertEqual(row['Taxonomy'], 'root;Eukaryota;Genus;Missing species')
            self.assertEqual(row['Conflicting_contigs'], '0')

    def test_numeric_lineage_without_root(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            self.setup_reports(p, [])
            path = p/'MAG.1/taxonomy_tax_per_pred.tsv'
            path.write_text('p1\t337465\tspecies\tMissing species\t2759;10;337465\n')
            nodes = read_tree(p/'reference_taxonomy.tsv')
            self.assertEqual(read_assignments(path, nodes), {'p1': 337465})
            self.assertEqual(nodes[337465][2], (1, 2759, 10, 337465))

    def test_missing_intermediate_uses_supported_ancestor(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            self.setup_reports(p, [])
            path = p/'MAG.1/taxonomy_tax_per_pred.tsv'
            path.write_text('p1\t337465\tspecies\tMissing species\t2759;10;12345;337465\n')
            nodes = read_tree(p/'reference_taxonomy.tsv')
            with self.assertWarnsRegex(UserWarning, 'using ancestor 10'):
                self.assertEqual(read_assignments(path, nodes), {'p1': 10})
            self.assertNotIn(337465, nodes)

    def test_missing_taxon_with_inconsistent_ancestry_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            self.setup_reports(p, [])
            (p/'MAG.1/taxonomy_tax_per_pred.tsv').write_text(
                'p1\t337465\tspecies\tMissing species\t1;10;337465\n')
            with self.assertRaisesRegex(ValueError, 'cannot resolve numeric lineage'):
                self.run_collect(p)

    def test_unknown_taxid_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            self.setup_reports(p, [999])
            with self.assertRaisesRegex(ValueError, '999'):
                self.run_collect(p)

    def test_empty_eukaryotic_dataset(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            (p/'inventory.tsv').write_text('MAG\tFASTA\n')
            (p/'quality.tsv').write_text('Name\tEukCC_lineage\n')
            self.assertEqual(self.run_collect(p), [])
            self.assertEqual((p/'out.tsv').read_text().strip(), '\t'.join(FIELDS))


if __name__ == '__main__':
    unittest.main()
