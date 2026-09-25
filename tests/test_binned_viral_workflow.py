"""Execute the real binned rules with scientific-tool stand-ins."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow/scripts'))
from collect_viral_bins import REQUIRED, write_table, read_table, read_fasta
from build_viral_statistics import DMC_CLASSES

ROOT = Path(__file__).resolve().parents[1]


@unittest.skipUnless(shutil.which('snakemake'), 'requires Snakemake')
class BinnedWorkflow(unittest.TestCase):
    def test_singleton_and_multiple_bins(self):
        for count in (1, 2):
            with self.subTest(count=count), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                shutil.copytree(ROOT / 'workflow', root / 'workflow', ignore=shutil.ignore_patterns('__pycache__', '.snakemake'))
                results = root / 'results'
                domains = results / 'domains/S.tsv'
                predictions = results / 'predictions/S.tsv'
                source = root / 'source.fa'
                source.write_text('>a\n' + 'A'*100 + '\n>b\n' + 'C'*100 + '\n')
                rows = [dict(zip(REQUIRED, ['S', 'metabat2', f'bin.{i}', str(source), 2, 200, .3, .3])) for i in range(count)]
                write_table(domains, REQUIRED, rows)
                write_table(predictions, ['Sequence Name', *DMC_CLASSES], [dict(zip(['Sequence Name', *DMC_CLASSES], [n, 0, 1, 0, 0, 0])) for n in ('a', 'b')])
                genomad = results / 'viruses/genomad/geNomad_S.filtered.renamed.contigs/S.filtered.renamed.contigs_summary/S.filtered.renamed.contigs_virus_summary.tsv'
                write_table(genomad, ['seq_name'], [{'seq_name':'a'}])
                db = root / 'db'; db.mkdir(); (db/'metadata.tsv').touch()
                (root/'workflow/test.smk').write_text(f'''
import os
RESULTS_DIR = {str(results)!r}
ENV_DIR = {str(ROOT/'envs')!r}
SAMPLES_MAG = ['S']
config = {{'binned_viruses': {{'min_viral_fraction': .5, 'separator_length': 100, 'min_ani':95, 'min_tcov':85, 'min_qcov':0}},
'checkv': {{'database': {str(db)!r}, 'threads':1}}, 'genomad': {{'database': {str(db/'metadata.tsv')!r}, 'threads':1}}, 'blast': {{'threads':1}}}}
rule bin_domain_report_per_assembly:
    output: RESULTS_DIR + '/domains/{{assembly}}.tsv'
    shell: 'exit 88'
rule deepmicroclass:
    output: RESULTS_DIR + '/predictions/{{assembly}}.tsv'
    shell: 'exit 88'
include: 'rules/3_mags/8_collect_viral_bins.smk'
rule build_binned_viral_dataset:
    input: rules.statistics_binned_viral_dataset.output, rules.viruses_dereplicated_binned_viruses.output
''')
                executables = root/'executables'; executables.mkdir()
                stub = f'#!{sys.executable}\n' + '''
import sys
from pathlib import Path
sys.path.insert(0, ''' + repr(str(root/'workflow/scripts')) + ''')
from collect_viral_bins import read_fasta, write_table
args=sys.argv[1:]
tool=Path(sys.argv[0]).name
if tool=='checkv':
    assert args[0]=='end_to_end'
    fasta, work=Path(args[-2]), Path(args[-1])
    write_table(work/'quality_summary.tsv', ['contig_id','checkv_quality','completeness'], [
        dict(contig_id=n,checkv_quality='High-quality' if n.endswith('.1') else 'Low-quality',completeness=95 if n.endswith('.1') else 30)
        for n,s in read_fasta(fasta)])
elif tool=='genomad':
    assert args[:2]==['end-to-end','--disable-find-proviruses']
    fasta,work=Path(args[-3]),Path(args[-2]); prefix=fasta.stem
    write_table(work/f'{prefix}_annotate/{prefix}_taxonomy.tsv', ['seq_name','lineage','n_genes_with_taxonomy'], [dict(seq_name=n,lineage='Viruses;Test',n_genes_with_taxonomy=3) for n,s in read_fasta(fasta)])
    write_table(work/f'{prefix}_summary/{prefix}_virus_summary.tsv', ['seq_name','virus_score','taxonomy'], [dict(seq_name=n,virus_score=.9,taxonomy='Viruses;Test') for n,s in read_fasta(fasta)])
elif tool=='blastn':
    records=read_fasta(args[args.index('-query')+1])
    with open(args[args.index('-out')+1],'w') as out:
        for n,s in records:
            for m,t in records:
                length=min(len(s),len(t))
                out.write(f'{n}\\t{m}\\t100\\t{length}\\t0\\t0\\t1\\t{length}\\t1\\t{length}\\t1e-20\\t100\\t{len(s)}\\t{len(t)}\\n')
elif tool=='seqtk':
    assert args[0]=='subseq'
    names=set(Path(args[2]).read_text().splitlines())
    for n,s in read_fasta(args[1]):
        if n in names: print(f'>{n}\\n{s}')
else: raise AssertionError(tool)
'''
                for name in ('checkv','genomad','blastn','seqtk'):
                    path=executables/name; path.write_text(stub); path.chmod(0o755)
                env=dict(os.environ, PATH=str(executables)+os.pathsep+str(Path(sys.executable).parent)+os.pathsep+os.environ['PATH'], XDG_CACHE_HOME=str(root/'cache'))
                run=subprocess.run([shutil.which('snakemake'), '-s','test.smk','--cores','2','build_binned_viral_dataset'], cwd=root/'workflow', env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                self.assertEqual(run.returncode,0,run.stdout + '\n' + '\n'.join(p.read_text() for p in (results/'logs').rglob('*.log')))
                output=results/'viruses/binned'
                _, stats=read_table(output/'statistics_binned_viral_dataset.tsv')
                self.assertEqual(len(stats), count)
                if count:
                    expected='S_metabat2_bin.1' if count==2 else 'S_metabat2_bin.0'
                    self.assertEqual((output/'all_viruses_dereplicated.txt').read_text(),expected+'\n')
                    self.assertEqual(read_fasta(output/'all_viruses_dereplicated.fna')[0][0], expected)
                    self.assertTrue(all(r['Cluster_size']==str(count) and r['geNomad_taxonomic_markers']=='3' for r in stats))
                else:
                    self.assertEqual((output/'all_viruses_dereplicated.fna').read_text(),'')
                    self.assertEqual(read_table(output/'checkv/quality_summary.tsv')[1],[])

if __name__=='__main__': unittest.main()
