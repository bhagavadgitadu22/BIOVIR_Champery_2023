import csv
import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location('collect_gtdbtk', ROOT / 'workflow/scripts/collect_all_gtdbtk_results.py')
COLLECT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(COLLECT)


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


class CollectGtdbtkTests(unittest.TestCase):
    def test_merge_preserves_dotted_names_and_all_metadata(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            bac, arc = [], []
            for sample in ('SampleA', 'SampleB'):
                b, a = root / f'{sample}.bac.tsv', root / f'{sample}.arc.tsv'
                b.write_text('user_genome\tclassification\tclosest_genome_reference\n'
                             'bin.1\td__Bacteria;p__P\tRS_GCF_1\n')
                a.write_text('user_genome\tclassification\n'
                             'bin.2.fa\td__Archaea;p__Q\n')
                bac.append(b)
                arc.append(a)
            COLLECT.collect(['SampleA', 'SampleB'], bac, arc, root / 'bac.tsv', root / 'arc.tsv')
            self.assertEqual([r['user_genome'] for r in read(root / 'bac.tsv')], ['SampleA_bin.1', 'SampleB_bin.1'])
            self.assertEqual([r['user_genome'] for r in read(root / 'arc.tsv')], ['SampleA_bin.2', 'SampleB_bin.2'])
            self.assertTrue(all(r['closest_genome_reference'] == 'RS_GCF_1' for r in read(root / 'bac.tsv')))

    def test_missing_domain_becomes_empty_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            b, a = root / 'bac.tsv', root / 'arc.tsv'
            b.write_text('user_genome\tclassification\twarnings\nbin.1\td__Bacteria\tN/A\n')
            COLLECT.ensure_summaries(b, a)
            self.assertEqual(read(a), [])
            COLLECT.collect(['S'], [b], [a], root / 'merged.bac.tsv', root / 'merged.arc.tsv')
            self.assertEqual(read(root / 'merged.arc.tsv'), [])
            self.assertEqual(read(root / 'merged.bac.tsv')[0]['warnings'], 'N/A')

    def test_missing_both_domains_is_not_silently_accepted(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with self.assertRaises(FileNotFoundError):
                COLLECT.ensure_summaries(root / 'bac.tsv', root / 'arc.tsv')

    def test_rejects_duplicate_ids_and_report_count_mismatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            b, a = root / 'bac.tsv', root / 'arc.tsv'
            b.write_text('user_genome\tclassification\nbin.1\td__Bacteria\n')
            a.write_text('user_genome\tclassification\nbin.1\td__Archaea\n')
            with self.assertRaisesRegex(ValueError, 'Duplicate pooled'):
                COLLECT.collect(['S'], [b], [a], root / 'out.bac.tsv', root / 'out.arc.tsv')
            self.assertFalse((root / 'out.bac.tsv').exists())
            with self.assertRaisesRegex(ValueError, 'counts differ'):
                COLLECT.collect(['S', 'T'], [b], [a], root / 'out.bac.tsv', root / 'out.arc.tsv')


@unittest.skipUnless(shutil.which('snakemake'), 'requires Snakemake')
class GtdbtkWorkflowTests(unittest.TestCase):
    def test_per_assembly_classification_and_collection(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for folder in ('workflow', 'envs'):
                shutil.copytree(ROOT / folder, root / folder, ignore=shutil.ignore_patterns('__pycache__', '.snakemake'))
            results = root / 'results'
            for sample in ('SampleA', 'SampleB'):
                bins = results / 'bins' / sample / 'refined'
                bins.mkdir(parents=True)
                (bins / 'bin.1.fa').write_text('>contig\nACGT\n')
            snakefile = root / 'workflow/test.smk'
            snakefile.write_text(f'''
import os
RESULTS_DIR = {str(results)!r}
ENV_DIR = {str(root / 'envs')!r}
SAMPLES_MAG = ['SampleA', 'SampleB']
config = {{'gtdbtk': {{'database': 'db', 'threads': 1}},
          'checkm2': {{'database': 'db', 'extension': 'fa', 'threads': 1}},
          'metawrap': {{'completeness': 50, 'contamination': 10}}}}
rule metawrap_refinement:
    output: bins=directory(RESULTS_DIR + '/bins/{{assembly}}/refined')
    shell: 'exit 88'
include: 'rules/2_mags/5_pre_drep_checkm_and_taxa.smk'
''')
            executable_dir = root / 'executables'
            executable_dir.mkdir()
            executable = executable_dir / 'gtdbtk'
            executable.write_text(f'''#!{sys.executable}
import sys
from pathlib import Path
assert sys.argv[1] == 'classify_wf'
assert '--mash_db' not in sys.argv
bins = Path(sys.argv[sys.argv.index('--genome_dir') + 1])
out = Path(sys.argv[sys.argv.index('--out_dir') + 1]) / 'classify'
out.mkdir(parents=True, exist_ok=True)
domain, lineage = ('bac120', 'd__Bacteria') if bins.parent.name == 'SampleA' else ('ar53', 'd__Archaea')
(out / f'gtdbtk.{{domain}}.summary.tsv').write_text('user_genome\\tclassification\\n' + 'bin.1\\t' + lineage + '\\n')
''')
            executable.chmod(0o755)
            result = subprocess.run([
                shutil.which('snakemake'), '--snakefile', str(snakefile), '--cores', '2', 'collect_all_gtdbtk_results',
            ], cwd=root / 'workflow', text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                env=dict(os.environ, PATH=str(executable_dir) + os.pathsep + os.environ['PATH'],
                         XDG_CACHE_HOME=str(root / 'cache')))
            self.assertEqual(result.returncode, 0, result.stdout)
            combined = results / 'bins/qc/pre_drep/gtdbtk/classify'
            self.assertEqual(read(combined / 'gtdbtk.bac120.summary.tsv'), [
                {'user_genome': 'SampleA_bin.1', 'classification': 'd__Bacteria'}])
            self.assertEqual(read(combined / 'gtdbtk.ar53.summary.tsv'), [
                {'user_genome': 'SampleB_bin.1', 'classification': 'd__Archaea'}])
            for sample in ('SampleA', 'SampleB'):
                self.assertTrue((results / f'logs/gtdbtk/{sample}.log').is_file())


if __name__ == '__main__':
    unittest.main()
