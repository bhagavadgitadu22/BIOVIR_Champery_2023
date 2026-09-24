import csv
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))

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
            gfa = root / 'graph.gfa'
            gfa.write_text('S\tp\tAAAA\nS\te\tAAA\nS\tpl\tAA\nS\tmissing\tA\n')
            m.build_report('sample', pred, dirs, output, gfa)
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
                'GFA_dominant_component', 'GFA_max_component_bin_fraction',
                'GFA_dominant_component_purity',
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

    def test_viral_candidate_groups(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pred = root / 'pred.tsv'
            fasta = root / 'b.fa'
            for label in ('EukaryoteVirus', 'ProkaryoteVirus'):
                scores = ['1' if c == label else '0' for c in m.CLASSES]
                pred.write_text('Sequence Name\t' + '\t'.join(m.CLASSES) + '\n'
                                'virus\t' + '\t'.join(scores) + '\n')
                for length, expected in ((4, 'Undetermined'), (5, 'Undetermined'), (6, label)):
                    with self.subTest(label=label, viral_fraction=length / 10):
                        fasta.write_text('>virus\n' + 'A' * length + '\n>missing\n'
                                         + 'A' * (10 - length) + '\n')
                        row = m.summarize(fasta, 's', 'b', m.predictions(pred))
                        self.assertEqual(row['Candidate_group'], expected)

    def test_graph_fractions_and_validation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            gfa = root / 'graph.gfa'
            # a--bridge--b includes a short segment outside the bin; z is isolated.
            gfa.write_text('S\ta\tAAAA\nS\tbridge\t*\tLN:i:2\n'
                           'S\tb\tAAAA\nS\tz\tAA\n'
                           'L\ta\t+\tbridge\t-\t0M\n'
                           'L\tbridge\t+\tb\t+\t0M\n')
            graph = m.graph_index(gfa)
            fasta = root / 'bin.fa'
            fasta.write_text('>sample_a\nAAAA\n>sample_b\nAAAA\n>sample_z\nAA\n')
            row = m.summarize(fasta, 'sample', 'b', {}, graph)
            self.assertEqual(row['GFA_dominant_component'], 'a')
            self.assertEqual(row['GFA_max_component_bin_fraction'], '0.8')
            self.assertEqual(row['GFA_dominant_component_purity'], '0.8')
            # Equal bin-bp contributions select the lexical component ID.
            fasta.write_text('>sample_bridge\nAA\n>sample_z\nAA\n')
            row = m.summarize(fasta, 'sample', 'b', {}, graph)
            self.assertEqual(row['GFA_dominant_component'], 'a')
            self.assertEqual(row['GFA_max_component_bin_fraction'], '0.5')
            self.assertEqual(row['GFA_dominant_component_purity'], '0.2')
            for text in ('>sample_unknown\nAA\n', '>sample_a\nA\n'):
                fasta.write_text(text)
                with self.assertRaises(ValueError):
                    m.summarize(fasta, 'sample', 'b', {}, graph)

    def test_duplicate_and_empty_fasta(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'b.fa'
            for text in ['', '>a\n', '>a\nAA\n>a\nAA\n']:
                path.write_text(text)
                with self.assertRaises(ValueError):
                    list(m.fasta_lengths(path))


if __name__ == '__main__':
    unittest.main()
