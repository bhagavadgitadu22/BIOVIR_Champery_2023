"""Check combined representative inputs and gene/annotation identity across domains."""
import csv
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'workflow/scripts'))
from build_combined_mag_inventory import build
from prepare_mag_genes import prepare, fasta_records, attributes
from annotate_mag_gff import annotate
from collect_grodon import collect


class MagAnalysisTests(unittest.TestCase):
    def test_combined_inventory_shared_contigs_empty_euk_and_collisions(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            a, b = p/'a.fa', p/'b.fa'
            a.write_text('>shared\nATGAAA\n')
            b.write_text('>shared\nATGAAA\n')
            prok, euk = p/'prok.tsv', p/'euk.tsv'
            prok.write_text(f'MAG\tFASTA\nS_bin.1\t{a}\n')
            euk.write_text(f'MAG\tFASTA\nS_metabat2_bin.1\t{b}\n')
            output, bins = p/'combined.tsv', p/'bins'
            build(prok, euk, output, bins)
            with output.open() as handle:
                rows = list(csv.DictReader(handle, delimiter='\t'))
            self.assertEqual([r['Genome_type'] for r in rows], ['prokaryotic', 'eukaryotic'])
            ids = [list(fasta_records(r['FASTA']))[0][0].split()[0] for r in rows]
            self.assertEqual(len(set(ids)), 2)
            self.assertEqual(a.read_text(), '>shared\nATGAAA\n')
            euk.write_text('MAG\tFASTA\n')
            build(prok, euk, output, bins)
            self.assertEqual([f.name for f in bins.iterdir()], ['S_bin.1.fa'])
            euk.write_text(f'MAG\tFASTA\nS_bin.1\t{b}\n')
            with self.assertRaisesRegex(ValueError, 'Duplicate MAG'):
                build(prok, euk, output, bins)

    def prepare_fixture(self, p, euk=False):
        fasta, faa, ffn, gff = [p/name for name in ('contigs.fa', 'raw.faa', 'raw.ffn', 'raw.gff')]
        fasta.write_text('>MAG_contig\nATGAAACCCGGGATGAAA\n>MAG_no_gene\nACGT\n')
        if euk:
            header = 'ref|MAG_contig|-|100|1e-20|2|0|17|17[17]:12[12]:6[6]|5[5]:0[0]:6[6]'
            faa.write_text(f'>{header}\nFMFH\n')
            ffn.write_text(f'>{header}\nTTTCATTTTCAT\n')
            gff.write_text('MAG_contig\tMetaEuk\tCDS\t13\t18\t50\t-\t0\tTarget_ID=ref;TCS_ID=ref|MAG_contig|-|0_CDS_0;Parent=ref|MAG_contig|-|0_exon_0\n'
                           'MAG_contig\tMetaEuk\tCDS\t1\t6\t50\t-\t0\tTarget_ID=ref;TCS_ID=ref|MAG_contig|-|0_CDS_1;Parent=ref|MAG_contig|-|0_exon_1\n')
        else:
            faa.write_text('>MAG_contig_1 # 1 # 18 # 1 # ID=1_1;partial=00;\nMKPGMK\n')
            ffn.write_text('>MAG_contig_1 # 1 # 18 # 1 # ID=1_1;partial=00;\nATGAAACCCGGGATGAAA\n')
            gff.write_text('MAG_contig\tProdigal\tCDS\t1\t18\t50\t+\t0\tID=1_1;partial=00\n')
        out_faa, out_ffn, out_gff = [p/name for name in ('MAG.faa', 'MAG.ffn', 'MAG.gff3')]
        prepare('MAG', 'eukaryotic' if euk else 'prokaryotic', fasta, faa, ffn, gff, out_faa, out_ffn, out_gff)
        return out_faa, out_ffn, out_gff

    def test_matching_gene_ids_and_spliced_eukaryotic_cds(self):
        for euk in (False, True):
            with self.subTest(euk=euk), tempfile.TemporaryDirectory() as tmp:
                faa, ffn, gff = self.prepare_fixture(Path(tmp), euk)
                self.assertEqual(list(fasta_records(faa))[0][0], 'MAG_CDS_000001')
                self.assertEqual(list(fasta_records(ffn))[0][0], 'MAG_CDS_000001')
                contents = gff.read_text()
                self.assertIn('##sequence-region MAG_no_gene 1 4', contents)
                self.assertIn('##FASTA\n>MAG_contig', contents)
                cds = [line.split('\t') for line in contents.split('##FASTA')[0].splitlines() if '\tCDS\t' in line]
                self.assertEqual(len(cds), 2 if euk else 1)
                for fields in cds:
                    self.assertEqual(attributes(fields[8])['locus_tag'], 'MAG_CDS_000001')
                if euk:
                    self.assertEqual(list(fasta_records(ffn))[0][1], 'TTTCATTTTCAT')
                    self.assertTrue(all(attributes(f[8])['Parent'] == 'MAG_CDS_000001_mRNA' for f in cds))
                    self.assertEqual([(f[3], f[4]) for f in cds], [('13', '18'), ('1', '6')])

    def test_eggnog_annotations_ribosomal_ids_and_unmatched_genes(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            _, _, gff = self.prepare_fixture(p, True)
            table, output, ribo = p/'eggnog.tsv', p/'annotated.gff3', p/'ribo.txt'
            for description, expected in [('40S ribosomal protein S1', 'MAG_CDS_000001\n'),
                                          ('ribosomal protein methyltransferase', ''), ('-', '')]:
                table.write_text(f'##emapper\n#query\tDescription\tGOs\nMAG_CDS_000001\t{description}\tGO:1,GO:2\n##done\n')
                annotate(gff, table, output, ribo)
                self.assertEqual(ribo.read_text(), expected)
                self.assertEqual(output.read_text().count('eggnog_GOs=GO:1%2CGO:2'), 2)
                self.assertEqual(output.read_text().split('##FASTA')[1], gff.read_text().split('##FASTA')[1])
            table.write_text('#query\tDescription\nother\tother protein\n')
            annotate(gff, table, output, ribo)
            self.assertIn('product=hypothetical%20protein', output.read_text())

    def test_grodon_tables_merge_by_column_not_position(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            a, b, output = p/'a.csv', p/'b.csv', p/'out.csv'
            a.write_text('MAG,d,CPB\nprok,2,0.3\n')
            b.write_text('MAG,GC,d\neuk,0.5,8\n')
            collect([a,b], output)
            with output.open() as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(rows[1], {'MAG':'euk', 'd':'8', 'CPB':'', 'GC':'0.5'})


if __name__ == '__main__':
    unittest.main()
