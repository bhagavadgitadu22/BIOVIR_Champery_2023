"""Test rejected-bin recovery and EukCC/dRep handoffs without external databases."""

import os
import io
from contextlib import redirect_stdout
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace as NS
import unittest


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'workflow/scripts'))
import extract_eukaryotic_candidates as PIPELINE
from prepare_eukaryotic_drep import prepare, read_eukcc
from run_eukaryotic_drep import run as run_drep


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

    def preparation_args(self, root, results):
        return NS(assemblies=['S'], selections=[root/'selection.tsv'],
                  candidate_bins=[root/'candidates'], results=[results],
                  completeness=30, contamination=10, bins=root/'assessed',
                  report=root/'qc.tsv', genome_info=root/'info.csv')

    def folder_results(self, work, rows, filename='eukcc.csv', delimiter='\t'):
        PIPELINE.write_table(work / filename, ['bin', 'completeness', 'contamination', 'ncbi_lng'],
                             [dict(bin=name, completeness=comp, contamination=cont, ncbi_lng='1-2759')
                              for name, comp, cont in rows], delimiter)

    def test_native_folder_results_and_unassessed_status(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            self.folder_results(work, [('S_metabat2_bin.1', 30, 9.9), ('S_metabat2_bin.2.fa', 'NA', 'NA')])
            self.folder_results(work, [('S_metacat_bin.1', 90, 0)], 'bad_quality.csv', ',')
            (work / 'missing_marker_genes.txt').write_text('/bins/S_comebin_bin.1.fa\n')
            result = read_eukcc(work)
            self.assertEqual(result['S_metabat2_bin.1']['Completeness'], 30)
            self.assertEqual(result['S_metabat2_bin.1']['EukCC_lineage'], '1-2759')
            self.assertEqual(result['S_metabat2_bin.2']['EukCC_status'], 'Not_assessed')
            self.assertEqual(result['S_metacat_bin.1']['EukCC_status'], 'Low_marker_support')
            self.assertEqual(result['S_comebin_bin.1']['EukCC_status'], 'No_marker_set')
            self.assertEqual(result['S_comebin_bin.1']['Completeness'], '')

    def test_missing_marker_header_does_not_create_extra_candidate(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.candidates(root)
            work = root / 'raw'
            self.folder_results(work, [('S_metabat2_metabat.2.fa', 9.94, 0)])
            (work/'missing_marker_genes.txt').write_text('bin\nS_comebin_comebin.1.fa\n')
            args = self.preparation_args(root, work)
            prepare(args)
            rows = PIPELINE.unique_rows(PIPELINE.read_table(args.report))
            self.assertEqual(set(rows), {'S_metabat2_metabat.2', 'S_comebin_comebin.1'})
            self.assertEqual(rows['S_comebin_comebin.1']['EukCC_status'], 'No_marker_set')
            self.assertEqual(rows['S_comebin_comebin.1']['Pass_QC'], 'False')
            self.assertEqual([p.stem for p in PIPELINE.fastas(args.bins)], ['S_metabat2_metabat.2'])

    def test_quality_thresholds_do_not_filter_preparation(self):
        for contamination, passed in ((9.999, True), (10, True), (10.001, False)):
            with self.subTest(contamination=contamination), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                self.candidates(root)
                work = root / 'eukcc/S/raw'
                self.folder_results(work, [('S_metabat2_metabat.2.fa', 30, contamination),
                                           ('S_comebin_comebin.1.fa', 29.999, 0)])
                args = self.preparation_args(root, work)
                prepare(args)
                self.assertEqual([p.stem for p in PIPELINE.fastas(args.bins)],
                                 ['S_comebin_comebin.1', 'S_metabat2_metabat.2'])
                self.assertEqual(len(PIPELINE.read_table(args.genome_info, ',')), 2)
                rows = PIPELINE.unique_rows(PIPELINE.read_table(args.report))
                self.assertEqual(rows['S_metabat2_metabat.2']['Pass_QC'], str(passed))
                self.assertEqual(rows['S_comebin_comebin.1']['Pass_QC'], 'False')

    def test_folder_report_formats(self):
        for filename, delimiter, column in [('eukcc.csv', ',', 'bin'), ('eukcc.tsv', '\t', 'fasta')]:
            with self.subTest(filename=filename), tempfile.TemporaryDirectory() as tmp:
                work = Path(tmp)
                PIPELINE.write_table(work/filename, [column, 'completeness', 'contamination'],
                                     [{column: '/bins/S_metabat2_bin.1.fa', 'completeness': 80,
                                       'contamination': 2}], delimiter)
                self.assertEqual(read_eukcc(work)['S_metabat2_bin.1']['Completeness'], 80)

    def test_missing_or_ambiguous_native_report_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            with self.assertRaisesRegex(ValueError, 'Expected one EukCC result table'):
                read_eukcc(work)
            for filename in ('eukcc.csv', 'eukcc.tsv'):
                self.folder_results(work, [], filename)
            with self.assertRaisesRegex(ValueError, 'Expected one EukCC result table'):
                read_eukcc(work)

    def test_drep_length_cutoff_and_final_reporting(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.candidates(root)
            names = ['S_comebin_comebin.1', 'S_metabat2_metabat.2']
            for name, length in zip(names, (49999, 50000)):
                (root/'candidates'/f'{name}.fa').write_text('>contig\n' + 'A' * length + '\n')
            self.folder_results(root/'raw', [(name, 30, 10) for name in names])
            args = self.preparation_args(root, root/'raw')
            prepare(args)
            run_drep(NS(bins=args.bins, genome_info=args.genome_info, work=root/'drep',
                        completeness=30, contamination=10, min_length=50000,
                        ani=.95, coverage=.3, threads=1))
            subprocess.run([
                sys.executable, ROOT/'workflow/scripts/build_final_mag_datasets.py',
                '--domain', 'eukaryotic', '--qc-report', args.report, '--drep', root/'drep',
                '--representatives', root/'final', '--final-report', root/'final.tsv',
            ], check=True)
            report = PIPELINE.unique_rows(PIPELINE.read_table(root/'final.tsv'))
            self.assertEqual(report[names[0]]['Pass_QC'], 'True')
            self.assertEqual(report[names[0]]['Representation'], 'Filtered_by_dRep')
            self.assertEqual(report[names[1]]['Representation'], 'Representative')
            self.assertEqual([p.stem for p in PIPELINE.fastas(root/'final')], [names[1]])

    def test_unassessed_candidates_stay_in_report_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.candidates(root)
            work = root / 'raw'
            self.folder_results(work, [])
            self.folder_results(work, [('S_metabat2_metabat.2', 90, 0)], 'bad_quality.csv')
            (work/'missing_marker_genes.txt').write_text('S_comebin_comebin.1\n')
            args = self.preparation_args(root, work)
            prepare(args)
            self.assertEqual(len(PIPELINE.read_table(args.report)), 2)
            self.assertEqual(PIPELINE.fastas(args.bins), [])
            self.assertEqual(PIPELINE.read_table(args.genome_info, ','), [])

    def test_inconsistent_results_fail(self):
        for rows, error in [
            ([('other', 30, 0)], 'result names differ'),
            ([('S_metabat2_metabat.2', 30, 0)] * 2, 'Duplicate MAG name'),
            ([('S_metabat2_metabat.2', 'nan', 0)], 'Invalid quality'),
        ]:
            with self.subTest(rows=rows), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                self.candidates(root)
                self.folder_results(root/'raw', rows)
                with self.assertRaisesRegex(ValueError, error):
                    prepare(self.preparation_args(root, root/'raw'))

    def test_missing_results_are_reported_and_excluded_from_drep(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.candidates(root)
            self.folder_results(root/'raw', [('S_metabat2_metabat.2', 30, 0)])
            args = self.preparation_args(root, root/'raw')
            PIPELINE.write_table(root/'empty.tsv', PIPELINE.SELECTION_FIELDS, [])
            (root/'empty_bins').mkdir()
            self.folder_results(root/'empty_raw', [])
            args.assemblies.append('empty')
            args.selections.append(root/'empty.tsv')
            args.candidate_bins.append(root/'empty_bins')
            args.results.append(root/'empty_raw')
            output = io.StringIO()
            with redirect_stdout(output):
                prepare(args)
            self.assertIn('S\t2\t1\t1\t0\n', output.getvalue())
            self.assertIn('empty\t0\t0\t0\t0\n', output.getvalue())
            rows = PIPELINE.unique_rows(PIPELINE.read_table(args.report))
            missing = rows['S_comebin_comebin.1']
            self.assertEqual(missing['EukCC_status'], 'Missing_result')
            self.assertEqual(missing['Pass_QC'], 'False')
            for field in ('Completeness', 'Contamination', 'EukCC_lineage', 'Intactness_score'):
                self.assertEqual(missing[field], '')
            self.assertEqual([p.stem for p in PIPELINE.fastas(args.bins)], ['S_metabat2_metabat.2'])
            self.assertEqual([r['genome'] for r in PIPELINE.read_table(args.genome_info, ',')],
                             ['S_metabat2_metabat.2.fa'])

    def test_all_results_missing_produces_empty_drep_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.candidates(root)
            self.folder_results(root/'raw', [])
            args = self.preparation_args(root, root/'raw')
            prepare(args)
            rows = PIPELINE.read_table(args.report)
            self.assertEqual(len(rows), 2)
            self.assertTrue(all(row['EukCC_status'] == 'Missing_result' for row in rows))
            self.assertEqual(PIPELINE.fastas(args.bins), [])
            self.assertEqual(PIPELINE.read_table(args.genome_info, ','), [])

    def test_empty_candidate_preparation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            prepare(NS(assemblies=[], selections=[], candidate_bins=[], results=[],
                       completeness=30, contamination=10, bins=root/'assessed',
                       report=root/'qc.tsv', genome_info=root/'info.csv'))
            self.assertEqual(PIPELINE.read_table(root/'qc.tsv'), [])
            self.assertEqual(PIPELINE.fastas(root/'assessed'), [])


@unittest.skipUnless(shutil.which('snakemake'), 'requires Snakemake')
class EukaryoticWorkflowTests(unittest.TestCase):
    def test_per_assembly_expansion_and_tool_handoffs(self):
        for passing_count in (0, 1, 2, -1):
            with self.subTest(passing_count=passing_count):
                self.run_workflow(passing_count)

    def run_workflow(self, passing_count):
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
            # Two assemblies with repeated original bin IDs exercise pooling.
            shutil.copytree(sources, results / 'bins/SampleB')
            for path in (results / 'bins/SampleB').rglob('*'):
                if path.is_file():
                    path.write_text(path.read_text().replace('SampleA', 'SampleB'))
            for path in (results / 'bins').rglob('*.fa'):
                path.write_text(path.read_text().replace('ACGT', 'ACGT' * 15000))
            (root / 'db').mkdir()
            snakefile = root / 'workflow/test.smk'
            # Only upstream scientific tools are replaced; the new rule file and
            # all its Python scripts are executed unchanged, including checkpoints.
            snakefile.write_text(f'''
import os
RESULTS_DIR = {str(results)!r}
ENV_DIR = {str(root / 'envs')!r}
SAMPLES_MAG = ['SampleA', 'SampleB']
config = {{'eukaryotic_mags': {{'candidate_policy': 'any_unrepresented', 'min_eukaryote_fraction': {1 if passing_count == -1 else .5}, 'completeness': 30, 'contamination': 10}},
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
include: 'rules/3_mags/7_extract_eukaryotic_mags.smk'
rule build_eukaryotic_mag_dataset:
    input: rules.final_eukaryotic_mag_dataset.output, rules.representative_eukaryotic_mag_inventory.output.inventory
''')
            executables = root / 'executables'
            executables.mkdir()
            eukcc = executables / 'eukcc'
            eukcc.write_text(f'''#!{sys.executable}
import csv, sys, os
from pathlib import Path
assert sys.argv[1:3] == ['folder', '--n_combine']
assert sys.argv[sys.argv.index('--n_combine') + 1] == '0'
out = Path(sys.argv[sys.argv.index('--out') + 1])
count = int(os.environ['EUK_PASSING_COUNT'])
assert count >= 0, 'EukCC must not run for empty candidate directories'
with (out / 'eukcc.csv').open('w') as handle, (out / 'missing_marker_genes.txt').open('w') as missing:
    writer = csv.writer(handle, delimiter='\\t')
    writer.writerow(['bin', 'completeness', 'contamination', 'ncbi_lng'])
    for path in sorted(Path(sys.argv[-1]).glob('*.fa')):
        if 'metacat.2' in path.name:
            missing.write(path.stem + '\\n')
            continue
        passes = 'SampleA' in path.name and (count == 2 or (count == 1 and 'comebin' in path.name))
        writer.writerow([path.stem, 30 if passes else 29.99, 10, '1-2759'])
''')
            drep = executables / 'dRep'
            drep.write_text(f'''#!{sys.executable}
import csv, shutil, sys
from pathlib import Path
assert '--genomeInfo' in sys.argv
assert float(sys.argv[sys.argv.index('-con') + 1]) == 10
assert float(sys.argv[sys.argv.index('-comp') + 1]) == 30
assert sys.argv[sys.argv.index('-N50W') + 1] == '0.5'
work = Path(sys.argv[2])
genomes = [Path(p) for p in sys.argv[sys.argv.index('-g') + 1:]]
assert len(genomes) == 4, 'dRep must receive all assessed bins, including below-threshold bins'
assert all('metacat.2' not in p.name for p in genomes)
with open(sys.argv[sys.argv.index('--genomeInfo') + 1]) as handle:
    quality = {{r['genome']: r for r in csv.DictReader(handle)}}
assert set(quality) == {{p.name for p in genomes}}
genomes = [p for p in genomes if float(quality[p.name]['completeness']) >= 30 and float(quality[p.name]['contamination']) <= 10]
assert len(genomes) == 2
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
                         XDG_CACHE_HOME=str(root / 'cache'), EUK_PASSING_COUNT=str(passing_count)))
            self.assertEqual(run.returncode, 0, run.stdout)
            final = results / 'bins/final_mag_dataset'
            report = PIPELINE.read_table(results / 'bins/final_mag_dataset/final_eukaryotic_MAG_report.tsv')
            stats = [r for r in report if r['Representation'] in ('Representative', 'Cluster_member')]
            empty_candidates = passing_count == -1
            passing_count = max(0, passing_count)
            expected = ['SampleA_comebin_comebin.1', 'SampleA_metacat_metacat.1'][:passing_count]
            self.assertEqual([r['Name'] for r in stats], expected)
            self.assertEqual([r['Representation'] for r in stats], ['Representative', 'Cluster_member'][:passing_count])
            self.assertEqual(len(report), 0 if empty_candidates else 6)
            self.assertEqual(len(PIPELINE.read_table(final / 'representative_eukaryotic_MAG_inventory.tsv')), int(passing_count > 0))
            self.assertEqual(PIPELINE.read_table(results/'bins/eukaryotic/dRep/run_status.tsv')[0]['Mode'],
                             {0:'empty',1:'singleton',2:'dRep'}[passing_count])
            self.assertFalse(list((results/'bins/eukaryotic/eukcc').rglob('quality.tsv')))
            for unassessed in (r for r in report if r['Name'].endswith('metacat.2')):
                self.assertEqual(unassessed['EukCC_status'], 'No_marker_set')
            assessed = PIPELINE.read_table(results/'bins/eukaryotic/qc/drep_genome_info.csv', ',')
            self.assertEqual(len(assessed), 4 if report else 0)


if __name__ == '__main__':
    unittest.main()
