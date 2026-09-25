"""Exercise configurable QC and reports with MAGs excluded from dRep."""

import csv
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest

SCRIPTS = Path(__file__).resolve().parents[1] / 'workflow' / 'scripts'


def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


class MagQualityFilteringTests(unittest.TestCase):
    def test_threshold_changes_and_filtered_reports(self):
        for completeness, contamination, passing in (
            (50, 10, ['boundary', 'good']),
            (80, 5, ['good']),
        ):
            with self.subTest(thresholds=(completeness, contamination)), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                bins = root / 'bins'
                bins.mkdir()
                checkm = root / 'checkm.tsv'
                checkm.write_text('Name\tCompleteness\tContamination\n'
                                 'boundary\t50\t10\ngood\t90\t2\n'
                                 'low\t49.9\t2\ndirty\t90\t10.1\n')
                for name in ('boundary', 'good', 'low', 'dirty'):
                    (bins / f'{name}.fa').write_text(f'>{name}\nACGT\n')
                taxonomy = root / 'taxonomy.tsv'
                taxonomy.write_text('user_genome\tclassification\n')
                report = root / 'pre.tsv'
                runpy.run_path(str(SCRIPTS / 'build_pre_drep_report.py'), init_globals={
                    'snakemake': SimpleNamespace(
                        input=SimpleNamespace(checkm=checkm, bac=taxonomy, arc=taxonomy, all_bins=bins),
                        params=SimpleNamespace(completeness=completeness, contamination=contamination),
                        output=SimpleNamespace(report=report))})
                rows = read_tsv(report)
                self.assertEqual([r['Name'] for r in rows if r['Pass_QC'] == 'True'], passing)

                drep = root / 'drep'
                tables = drep / 'data_tables'
                tables.mkdir(parents=True)
                winners = drep / 'dereplicated_genomes'
                winners.mkdir()
                (winners / 'good.fa').write_text('>good\nACGT\n')
                clusters = tables / 'Cdb.csv'
                clusters.write_text('genome,secondary_cluster\n' + ''.join(f'{name}.fa,1\n' for name in passing))
                final = root / 'final.tsv'
                names = root / 'names.txt'
                representatives = root / 'finalBins'
                runpy.run_path(str(SCRIPTS / 'build_final_mag_datasets.py'), init_globals={
                    'snakemake': SimpleNamespace(
                        input=SimpleNamespace(drep=drep, all_bins=bins, report=report),
                        output=SimpleNamespace(report=final, representatives=representatives,
                                               representative_names=names))})
                final_rows = {r['Name']: r for r in read_tsv(final)}
                self.assertEqual(len(final_rows), 4)
                self.assertEqual(final_rows['good']['Representation'], 'Representative')
                self.assertEqual(final_rows['boundary']['Representation'],
                                 'Cluster_member' if 'boundary' in passing else 'Filtered_by_dRep')
                self.assertEqual(final_rows['low']['Representation'], 'Filtered_by_dRep')
                self.assertEqual(final_rows['dirty']['dRep_cluster'], '')
                self.assertEqual(names.read_text(), 'good\n')
                self.assertEqual([p.name for p in representatives.iterdir()], ['good.fa'])

                statistics = root / 'statistics.tsv'
                result = subprocess.run([
                    sys.executable, str(SCRIPTS / 'build_mag_statistics.py'),
                    '--checkm', str(checkm), '--qc-report', str(report),
                    '--gtdbtk-bac', str(taxonomy), '--gtdbtk-arc', str(taxonomy),
                    '--clusters', str(clusters), '--representatives', str(winners),
                    '--output', str(statistics),
                ], capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                stats = {r['MAG name']: r for r in read_tsv(statistics)}
                self.assertEqual(sorted(stats), passing)
                self.assertEqual(stats['good']['Cluster representative'], 'good')
                if 'boundary' in passing:
                    self.assertEqual(stats['boundary']['Cluster representative'], 'good')
                    self.assertEqual(stats['boundary']['dRep cluster'], stats['good']['dRep cluster'])
                self.assertEqual(stats['good']['Cluster size'], str(len(passing)))
                self.assertNotIn('low', stats)
                self.assertNotIn('dirty', stats)


if __name__ == '__main__':
    unittest.main()
