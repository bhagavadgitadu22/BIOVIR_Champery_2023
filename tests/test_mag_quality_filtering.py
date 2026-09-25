"""Exercise configurable QC and reports with MAGs excluded from dRep."""

import csv
from pathlib import Path
import runpy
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
                drep = root / 'drep'
                tables = drep / 'data_tables'
                tables.mkdir(parents=True)
                winners = drep / 'dereplicated_genomes'
                winners.mkdir()
                (winners / 'good.fa').write_text('>good\nACGT\n')
                clusters = tables / 'Cdb.csv'
                clusters.write_text('genome,secondary_cluster\n' + ''.join(f'{name}.fa,1\n' for name in passing))
                final = root / 'final.tsv'
                representatives = root / 'finalBins'
                runpy.run_path(str(SCRIPTS / 'build_final_mag_datasets.py'), init_globals={
                    'snakemake': SimpleNamespace(
                        input=SimpleNamespace(drep=drep, all_bins=bins, checkm=checkm, bac=taxonomy, arc=taxonomy),
                        params=SimpleNamespace(completeness=completeness, contamination=contamination),
                        output=SimpleNamespace(report=final, representatives=representatives))})
                final_rows = {r['Name']: r for r in read_tsv(final)}
                self.assertEqual(len(final_rows), 4)
                self.assertEqual(final_rows['good']['Representation'], 'Representative')
                self.assertEqual(final_rows['boundary']['Representation'],
                                 'Cluster_member' if 'boundary' in passing else 'Filtered_by_dRep')
                self.assertEqual(final_rows['low']['Representation'], 'Filtered_by_dRep')
                self.assertEqual(final_rows['dirty']['dRep_cluster'], '')
                self.assertEqual(sorted(r['Name'] for r in final_rows.values() if r['Pass_QC'] == 'True'), passing)
                self.assertEqual([p.name for p in representatives.iterdir()], ['good.fa'])

                self.assertEqual(final_rows['good']['Cluster_representative'], 'good')
                self.assertEqual(final_rows['good']['Cluster_size'], str(len(passing)))
                if 'boundary' in passing:
                    self.assertEqual(final_rows['boundary']['Cluster_representative'], 'good')
                self.assertEqual(final_rows['low']['Cluster_representative'], '')


if __name__ == '__main__':
    unittest.main()
