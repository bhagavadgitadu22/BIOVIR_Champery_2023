"""Test rejected-bin recovery and EukCC/dRep handoffs without external databases."""

import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace as NS
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("eukaryotic_mags", ROOT / "workflow/scripts/eukaryotic_mag_pipeline.py")
PIPELINE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(PIPELINE)


def fasta(path, *contigs):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f">{contig}\nACGT\n" for contig in contigs))


class EukaryoticMagTests(unittest.TestCase):
    def candidates(self, root, policy="any_unrepresented"):
        for directory in ("metabat2", "comebin", "metacat", "refined"):
            (root / directory).mkdir(exist_ok=True)
        fasta(root / "refined/bin.1.fa", "S_a", "S_b")
        fasta(root / "metabat2/metabat.1.fa", "S_a")
        fasta(root / "metabat2/metabat.2.fa", "S_a", "S_c")
        fasta(root / "comebin/comebin.1.fa", "S_d")
        PIPELINE.write_table(root / 'domains.tsv',
                             ['Assembly', 'Source_binner', 'Original_bin_ID', 'Hard_fraction_Eukaryote'], [
                                 dict(Assembly='S', Source_binner=binner, Original_bin_ID=name, Hard_fraction_Eukaryote=.75)
                                 for binner, name in [('metabat2', 'metabat.1'), ('metabat2', 'metabat.2'), ('comebin', 'comebin.1')]
                             ])
        args = NS(assembly="S", policy=policy, bins=root / "candidates", report=root / "selection.tsv",
                  domain_report=root / 'domains.tsv', min_eukaryote_fraction=.5,
                  **{name: root / name for name in ("metabat2", "comebin", "metacat", "refined")})
        PIPELINE.extract(args)
        PIPELINE.inventory(NS(reports=[args.report], inventory=root / "inventory.tsv", report=root / "all.tsv"))
        return args

    def test_selection_preserves_whole_bins_and_dotted_names(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = self.candidates(root)
            rows = PIPELINE.unique_rows(PIPELINE.read_table(args.report))
            self.assertEqual(rows['S_metabat2_metabat.1']['Candidate'], 'False')
            self.assertEqual(rows['S_metabat2_metabat.2']['MetaWRAP_retained_fraction'], '0.5')
            self.assertEqual(rows['S_comebin_comebin.1']['MetaWRAP_retained_fraction'], '0')
            self.assertEqual(set(PIPELINE.fasta_lengths(args.bins / 'S_metabat2_metabat.2.fa')), {'S_a', 'S_c'})
            self.assertEqual(sorted(p.stem for p in PIPELINE.fastas(args.bins)), ['S_comebin_comebin.1', 'S_metabat2_metabat.2'])
            args.policy = 'zero_overlap'
            PIPELINE.extract(args)
            self.assertEqual([p.stem for p in PIPELINE.fastas(args.bins)], ['S_comebin_comebin.1'])

    def test_eukaryote_fraction_is_strict_and_required(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = self.candidates(root)
            domains = PIPELINE.read_table(args.domain_report)
            domains[1]['Hard_fraction_Eukaryote'] = .5
            domains[2]['Hard_fraction_Eukaryote'] = .50001
            PIPELINE.write_table(args.domain_report, list(domains[0]), domains)
            PIPELINE.extract(args)
            self.assertEqual([p.stem for p in PIPELINE.fastas(args.bins)], ['S_comebin_comebin.1'])
            PIPELINE.write_table(args.domain_report, list(domains[0]), domains[:-1])
            with self.assertRaisesRegex(ValueError, 'missing from domain report'):
                PIPELINE.extract(args)

    def test_collision_fails_instead_of_overwriting(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = self.candidates(root)
            fasta(root / 'metabat2/metabat.2.fna', 'S_z')
            with self.assertRaisesRegex(ValueError, 'Duplicate MAG name'):
                PIPELINE.extract(args)

    def test_same_original_id_from_different_binners_is_preserved(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = self.candidates(root)
            domains = PIPELINE.read_table(args.domain_report)
            for binner in ('metabat2', 'comebin', 'metacat'):
                fasta(root / binner / 'bin.1.fa', f'S_{binner}_unique')
                domains.append(dict(Assembly='S', Source_binner=binner,
                                    Original_bin_ID='bin.1', Hard_fraction_Eukaryote=.9))
            PIPELINE.write_table(args.domain_report, list(domains[0]), domains)
            PIPELINE.extract(args)
            rows = PIPELINE.unique_rows(PIPELINE.read_table(args.report))
            for binner in ('metabat2', 'comebin', 'metacat'):
                name = f'S_{binner}_bin.1'
                self.assertEqual(rows[name]['Original_bin_ID'], 'bin.1')
                self.assertEqual(rows[name]['Source_binner'], binner)
                self.assertEqual(set(PIPELINE.fasta_lengths(args.bins / f'{name}.fa')),
                                 {f'S_{binner}_unique'})

    def test_eukcc_exit_codes_and_output_validation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = NS(fasta=str(root / 'S_metabat2_bin.1.fa'), database='db', threads=4,
                      work=root / 'raw', output=root / 'quality.tsv')
            for code, status in ((201, 'No_marker_set'), (204, 'No_proteins')):
                with patch.object(PIPELINE.subprocess, 'run', return_value=NS(returncode=code)):
                    PIPELINE.assess(args)
                self.assertEqual(PIPELINE.read_table(args.output)[0]['EukCC_status'], status)
            with patch.object(PIPELINE.subprocess, 'run', return_value=NS(returncode=1)):
                with self.assertRaises(subprocess.CalledProcessError):
                    PIPELINE.assess(args)

            def assessed(command, **kwargs):
                self.assertEqual(command[:3], ['eukcc', 'single', '--DNA'])
                PIPELINE.write_table(args.work / 'eukcc.tsv',
                                     ['fasta', 'completeness', 'contamination', 'ncbi_lng'],
                                     [dict(fasta=args.fasta, completeness=50, contamination=9.9, ncbi_lng='1-2759')])
                return NS(returncode=0)

            with patch.object(PIPELINE.subprocess, 'run', side_effect=assessed):
                PIPELINE.assess(args)
            row = PIPELINE.read_table(args.output)[0]
            self.assertEqual(row['Name'], 'S_metabat2_bin.1')
            self.assertEqual(row['Completeness'], '50.0')
            self.assertEqual(row['EukCC_lineage'], '1-2759')

    def test_strict_threshold_and_singleton_or_empty_outputs(self):
        for contamination, expected in ((9.999, ['S_metabat2_metabat.2']), (10, [])):
            with self.subTest(contamination=contamination), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                self.candidates(root)
                qualities = []
                for name, comp, cont in [('S_metabat2_metabat.2', 50, contamination), ('S_comebin_comebin.1', 49.999, 0)]:
                    path = root / f'{name}.tsv'
                    PIPELINE.write_table(path, PIPELINE.QUALITY_FIELDS, [dict(
                        Name=name, Completeness=comp, Contamination=cont,
                        EukCC_lineage='1-2759', EukCC_status='Assessed')])
                    qualities.append(path)
                prep = NS(inventory=root / 'inventory.tsv', quality=qualities, completeness=50,
                          contamination=10, bins=root / 'passing', report=root / 'qc.tsv', genome_info=root / 'info.csv')
                PIPELINE.prepare(prep)
                self.assertEqual([p.stem for p in PIPELINE.fastas(prep.bins)], expected)
                drep = NS(bins=prep.bins, genome_info=prep.genome_info, work=root / 'drep',
                          threads=2, completeness=50, contamination=10, ani=.95, coverage=.3)
                with patch.object(PIPELINE.subprocess, 'run') as run:
                    PIPELINE.dereplicate(drep)
                    run.assert_not_called()
                output = NS(report=prep.report, drep=drep.work, bins=root / 'finalBins',
                            final_report=root / 'final.tsv', statistics=root / 'statistics.tsv',
                            inventory=root / 'representatives.tsv', names=root / 'names.txt')
                PIPELINE.finalize(output)
                self.assertEqual([r['Name'] for r in PIPELINE.read_table(output.statistics)], expected)
                self.assertEqual(len(PIPELINE.read_table(output.final_report)), 2)
                self.assertEqual([r['MAG'] for r in PIPELINE.read_table(output.inventory)], expected)

    def test_no_candidates_produces_empty_dataset(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            PIPELINE.inventory(NS(reports=[], inventory=root / 'inventory.tsv', report=root / 'selection.tsv'))
            PIPELINE.prepare(NS(inventory=root / 'inventory.tsv', quality=[], completeness=50,
                                contamination=10, bins=root / 'passing', report=root / 'qc.tsv', genome_info=root / 'info.csv'))
            PIPELINE.dereplicate(NS(bins=root / 'passing', genome_info=root / 'info.csv', work=root / 'drep'))
            PIPELINE.finalize(NS(report=root / 'qc.tsv', drep=root / 'drep', bins=root / 'finalBins',
                                 final_report=root / 'final.tsv', statistics=root / 'statistics.tsv',
                                 inventory=root / 'representatives.tsv', names=root / 'names.txt'))
            self.assertEqual(PIPELINE.read_table(root / 'statistics.tsv'), [])
            self.assertEqual((root / 'names.txt').read_text(), '')


@unittest.skipUnless(shutil.which('snakemake'), 'requires Snakemake')
class EukaryoticWorkflowTests(unittest.TestCase):
    def test_checkpoint_expansion_and_tool_handoffs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            shutil.copytree(ROOT / 'workflow', root / 'workflow', ignore=shutil.ignore_patterns('__pycache__', '.snakemake'))
            shutil.copytree(ROOT / 'envs', root / 'envs')
            results = root / 'results'
            sources = results / 'bins/SampleA'
            fasta(sources / 'metabat2/metabat.1.fa', 'SampleA_a')
            fasta(sources / 'comebin/comebin.1.fa', 'SampleA_a', 'SampleA_c')
            fasta(sources / 'metacat/bins_only/metacat.1.fa', 'SampleA_d')
            fasta(sources / 'metacat/bins_only/metacat.2.fa', 'SampleA_e')
            fasta(sources / 'metawrap/metawrap_50_10_bins/bin.1.fa', 'SampleA_a')
            PIPELINE.write_table(sources / 'domains.tsv',
                                 ['Assembly', 'Source_binner', 'Original_bin_ID', 'Hard_fraction_Eukaryote'], [
                                     dict(Assembly='SampleA', Source_binner=binner, Original_bin_ID=name, Hard_fraction_Eukaryote=.75)
                                     for binner, name in [('metabat2', 'metabat.1'), ('comebin', 'comebin.1'),
                                                         ('metacat', 'metacat.1'), ('metacat', 'metacat.2')]
                                 ])
            (root / 'db').mkdir()
            snakefile = root / 'workflow/test.smk'
            # Only upstream scientific tools are replaced; the new rule file and
            # all its Python scripts are executed unchanged, including checkpoints.
            snakefile.write_text(f'''
import os
RESULTS_DIR = {str(results)!r}
ENV_DIR = {str(root / 'envs')!r}
SAMPLES_MAG = ['SampleA']
config = {{'eukaryotic_mags': {{'candidate_policy': 'any_unrepresented', 'min_eukaryote_fraction': .5, 'completeness': 50, 'contamination': 10}},
          'eukcc': {{'threads': 1, 'database': {str(root / 'db')!r}}},
          'eukaryotic_drep': {{'threads': 1, 'ani': .95, 'coverage': .3}}}}
rule metabat2:
    output: directory(RESULTS_DIR + '/bins/{{assembly}}/metabat2')
    shell: 'exit 88'
rule comebin:
    output: directory(RESULTS_DIR + '/bins/{{assembly}}/comebin')
    shell: 'exit 88'
rule metacat_bins_only:
    output: folder=directory(RESULTS_DIR + '/bins/{{assembly}}/metacat/bins_only')
    shell: 'exit 88'
rule metawrap_refinement:
    output: bins=directory(RESULTS_DIR + '/bins/{{assembly}}/metawrap/metawrap_50_10_bins')
    shell: 'exit 88'
rule bin_domain_report_per_assembly:
    output: RESULTS_DIR + '/bins/{{assembly}}/domains.tsv'
    shell: 'exit 88'
include: 'rules/2_mags/7_extract_eukaryotic_mags.smk'
rule build_eukaryotic_mag_dataset:
    input: rules.final_eukaryotic_mag_dataset.output, rules.eukaryotic_candidate_inventory.output.report
''')
            executables = root / 'executables'
            executables.mkdir()
            eukcc = executables / 'eukcc'
            eukcc.write_text(f'''#!{sys.executable}
import csv, sys
from pathlib import Path
assert sys.argv[1:3] == ['single', '--DNA']
out = Path(sys.argv[sys.argv.index('--out') + 1])
with (out / 'eukcc.tsv').open('w') as handle:
    writer = csv.writer(handle, delimiter='\\t')
    writer.writerow(['fasta', 'completeness', 'contamination', 'ncbi_lng'])
    writer.writerow([sys.argv[-1], 80, 10 if 'metacat.2' in sys.argv[-1] else 2, '1-2759'])
''')
            drep = executables / 'dRep'
            drep.write_text(f'''#!{sys.executable}
import csv, shutil, sys
from pathlib import Path
assert '--genomeInfo' in sys.argv
assert sys.argv[sys.argv.index('-con') + 1] == '10.0'
assert sys.argv[sys.argv.index('-N50W') + 1] == '0.5'
work = Path(sys.argv[2])
genomes = [Path(p) for p in sys.argv[sys.argv.index('-g') + 1:]]
assert len(genomes) == 2
assert all('metacat.2' not in p.name for p in genomes)
(work / 'data_tables').mkdir()
(work / 'dereplicated_genomes').mkdir()
with (work / 'data_tables/Cdb.csv').open('w') as handle:
    writer = csv.writer(handle)
    writer.writerow(['genome', 'secondary_cluster'])
    writer.writerows((p.name, '1_1') for p in genomes)
shutil.copy2(genomes[0], work / 'dereplicated_genomes' / genomes[0].name)
''')
            for path in (eukcc, drep):
                path.chmod(0o755)
            run = subprocess.run([
                shutil.which('snakemake'), '--snakefile', str(snakefile), '--cores', '2',
                'build_eukaryotic_mag_dataset',
            ], cwd=root / 'workflow', text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                env=dict(os.environ, PATH=str(executables) + os.pathsep + os.environ['PATH'],
                         XDG_CACHE_HOME=str(root / 'cache')))
            self.assertEqual(run.returncode, 0, run.stdout)
            final = results / 'bins/eukaryotic/final_mag_dataset'
            stats = PIPELINE.read_table(final / 'statistics_eukaryotic_mag_dataset.tsv')
            self.assertEqual([r['Name'] for r in stats], ['SampleA_comebin_comebin.1', 'SampleA_metacat_metacat.1'])
            self.assertEqual([r['Representation'] for r in stats], ['Representative', 'Cluster_member'])
            self.assertEqual(len(PIPELINE.read_table(final / 'final_eukaryotic_MAG_report.tsv')), 3)
            self.assertEqual(len(PIPELINE.read_table(final / 'representative_MAG_inventory.tsv')), 1)


if __name__ == '__main__':
    unittest.main()
