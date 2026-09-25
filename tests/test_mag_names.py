"""Preserve dotted MAG IDs across collection, QC, dRep and final reports."""
import csv
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
from types import SimpleNamespace as NS
import unittest

SCRIPTS = Path(__file__).resolve().parents[1] / 'workflow/scripts'


def run_script(name, **kwargs):
    runpy.run_path(str(SCRIPTS / name), init_globals={'snakemake': NS(**kwargs)})


def rows(path, delimiter='\t'):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


class MagNameTests(unittest.TestCase):
    def test_dotted_names_through_pipeline(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs, reports = [], []
            for sample in ('SampleA', 'SampleB'):
                bins = root / sample
                bins.mkdir()
                for name in ('bin.1', 'bin.2'):
                    (bins / f'{name}.fa').write_text(f'>{sample}_{name}\nACGT\n')
                report = bins / 'quality.tsv'
                report.write_text('Name\tCompleteness\tContamination\nbin.1\t90\t2\nbin.2.fa\t80\t3\n')
                inputs.append(bins)
                reports.append(report)
            pooled = root / 'pooled'
            quality = root / 'quality.tsv'
            run_script('collect_all_checkm2_bins.py', input=NS(bins=inputs, reports=reports),
                       params=NS(assemblies=['SampleA', 'SampleB']), output=NS(bins=pooled, quality=quality))
            names = ['SampleA_bin.1', 'SampleA_bin.2', 'SampleB_bin.1', 'SampleB_bin.2']
            self.assertEqual([r['Name'] for r in rows(quality)], names)
            self.assertEqual(sorted(p.name for p in pooled.iterdir()), [n + '.fa' for n in names])
            genome_info = root / 'genome_info.csv'
            run_script('pre_drep_to_drep.py', input=NS(checkm=quality), output=NS(genome_info=genome_info))
            self.assertEqual([r['genome'] for r in rows(genome_info, ',')], [n + '.fa' for n in names])
            taxonomy = root / 'taxonomy.tsv'
            taxonomy.write_text('user_genome\tclassification\n' + ''.join(f'{n}\td__Bacteria\n' for n in names))
            report = root / 'pre.tsv'
            run_script('build_pre_drep_report.py', input=NS(checkm=quality, bac=taxonomy, arc=taxonomy, all_bins=pooled),
                       params=NS(completeness=50, contamination=10), output=NS(report=report))
            self.assertEqual([r['Name'] for r in rows(report)], names)
            self.assertTrue(all(r['Taxonomy'] == 'd__Bacteria' for r in rows(report)))
            drep = root / 'drep'
            (drep / 'data_tables').mkdir(parents=True)
            winners = drep / 'dereplicated_genomes'
            winners.mkdir()
            clusters = drep / 'data_tables/Cdb.csv'
            clusters.write_text('genome,secondary_cluster\n' + ''.join(f'{n}.fa,1\n' for n in names))
            (winners / f'{names[0]}.fa').write_text('>contig\nACGT\n')
            final = root / 'final.tsv'
            final_bins = root / 'finalBins'
            names_file = root / 'names.txt'
            run_script('build_final_mag_datasets.py', input=NS(drep=drep, all_bins=pooled, report=report),
                       output=NS(report=final, representatives=final_bins, representative_names=names_file))
            self.assertEqual(names_file.read_text(), names[0] + '\n')
            self.assertEqual([r['Name'] for r in rows(final)], names)
            output = root / 'statistics.tsv'
            result = subprocess.run([sys.executable, str(SCRIPTS / 'build_mag_statistics.py'),
                                     '--checkm', str(quality), '--qc-report', str(report),
                                     '--gtdbtk-bac', str(taxonomy), '--gtdbtk-arc', str(taxonomy),
                                     '--clusters', str(clusters), '--representatives', str(winners),
                                     '--output', str(output)], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual([r['MAG name'] for r in rows(output)], names)
            self.assertTrue(all(r['Cluster representative'] == names[0] for r in rows(output)))

    def test_collection_rejects_duplicate_names(self):
        for duplicate_files in (False, True):
            with self.subTest(duplicate_files=duplicate_files), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                bins = root / 'bins'
                bins.mkdir()
                (bins / 'bin.1.fa').write_text('>a\nACGT\n')
                if duplicate_files:
                    (bins / 'bin.1.fna').write_text('>b\nACGT\n')
                report = root / 'quality.tsv'
                report.write_text('Name\tCompleteness\tContamination\n' + 'bin.1\t90\t2\n' * 2)
                with self.assertRaisesRegex(ValueError, 'Duplicate'):
                    run_script('collect_all_checkm2_bins.py', input=NS(bins=[bins], reports=[report]),
                               params=NS(assemblies=['SampleA']),
                               output=NS(bins=root / 'pooled', quality=root / 'combined.tsv'))


if __name__ == '__main__':
    unittest.main()
