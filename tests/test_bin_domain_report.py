import csv
import importlib.util
from pathlib import Path
import tempfile
import unittest

spec = importlib.util.spec_from_file_location('report', Path(__file__).resolve().parents[1] / 'workflow/scripts/build_bin_domain_report.py')
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


class DomainReportTests(unittest.TestCase):
    def test_weighting_and_plasmid_routing(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pred = root / 'pred.tsv'
            pred.write_text('Sequence Name\t' + '\t'.join(m.CLASSES) + '\n'
                            'p\t0\t0\t0\t4\t0\n'
                            'e\t3\t0\t0\t1\t0\n'
                            'pl\t0\t0\t2\t0\t0\n')
            dirs = []
            for binner in ['metabat2', 'comebin', 'metacat']:
                folder = root / binner
                folder.mkdir()
                (folder / 'bin.fa').write_text('>p\nAAAA\n>e description\nAAA\n>pl\nAA\n>missing\nA\n')
                dirs.append((binner, folder))
            output = root / 'report.tsv'
            m.build_report('sample', pred, dirs, output)
            with output.open() as handle:
                rows = list(csv.DictReader(handle, delimiter='\t'))
            self.assertEqual(len(rows), 3)
            self.assertEqual({r['Source_binner'] for r in rows}, {'metabat2', 'comebin', 'metacat'})
            self.assertEqual(list(rows[0]), [
                'Assembly', 'Source_binner', 'Original_bin_ID', 'Source_FASTA',
                'Contig_count', 'Total_length', 'Candidate_group',
                'Hard_fraction_Eukaryote', 'Hard_fraction_EukaryoteVirus',
                'Hard_fraction_Plasmid', 'Hard_fraction_Prokaryote', 'Hard_fraction_ProkaryoteVirus',
                'Proportional_fraction_Eukaryote', 'Proportional_fraction_EukaryoteVirus',
                'Proportional_fraction_Plasmid', 'Proportional_fraction_Prokaryote',
                'Proportional_fraction_ProkaryoteVirus',
            ])
            row = rows[0]
            self.assertEqual(row['Total_length'], '10')
            self.assertEqual(row['Contig_count'], '4')
            self.assertEqual(row['Hard_fraction_Prokaryote'], '0.4')
            self.assertEqual(row['Hard_fraction_Plasmid'], '0.2')
            self.assertEqual(row['Proportional_fraction_Prokaryote'], '0.475')
            self.assertEqual(row['Proportional_fraction_Eukaryote'], '0.225')
            self.assertEqual(row['Candidate_group'], 'Prokaryotic')
            self.assertAlmostEqual(sum(float(row[f'Hard_fraction_{c}']) for c in m.CLASSES), 0.9)
            self.assertAlmostEqual(sum(float(row[f'Proportional_fraction_{c}']) for c in m.CLASSES), 0.9)

    def test_ties_zero_and_exact_half(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pred = root / 'pred.tsv'
            header = 'Sequence Name\t' + '\t'.join(m.CLASSES) + '\n'
            pred.write_text(header + 'tie\t1\t0\t0\t1\t0\nzero\t0\t0\t0\t0\t0\ne\t1\t0\t0\t0\t0\n')
            scores = m.predictions(pred)
            self.assertEqual(scores['tie'], (5, [0.5, 0., 0., 0.5, 0., 0.]))
            self.assertEqual(scores['zero'][1][-1], 1)
            fasta = root / 'b.fa'
            fasta.write_text('>e\nAA\n>tie\nA\n>zero\nA\n')
            row = m.summarize(fasta, 's', 'b', scores)
            self.assertEqual(row['Candidate_group'], 'Undetermined')
            self.assertAlmostEqual(sum(float(row[f'Hard_fraction_{c}']) for c in m.CLASSES), 0.5)
            self.assertAlmostEqual(sum(float(row[f'Proportional_fraction_{c}']) for c in m.CLASSES), 0.75)
            for score in ['-1', 'nan', 'inf']:
                pred.write_text(header + f'x\t{score}\t0\t0\t0\t0\n')
                with self.assertRaises(ValueError):
                    m.predictions(pred)

    def test_duplicate_and_empty_fasta(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'b.fa'
            for text in ['', '>a\n', '>a\nAA\n>a\nAA\n']:
                path.write_text(text)
                with self.assertRaises(ValueError):
                    list(m.fasta_lengths(path))


if __name__ == '__main__':
    unittest.main()
