import csv
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace as Args

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow/scripts'))
import build_binned_viral_dataset as b
import build_viral_statistics as v


class BinnedViruses(unittest.TestCase):
    def test_selection_counts_merge_and_statistics(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            source = p/'raw.fa'
            source.write_text('>a\nACGN\n>b\nTTTT\n>c\nGG\n')
            report, pred, gs = [p/x for x in ('domains.tsv','pred.tsv','gs.tsv')]
            rows = []
            for method, fraction in [('metabat2', .3), ('comebin', .3), ('metacat', .2)]:
                rows.append(dict(zip(b.REQUIRED, ['S', method, 'bin.1', str(source), 3, 10, fraction, .3])))
            b.write_table(report,b.REQUIRED,rows)
            b.write_table(pred,['Sequence Name',*v.DMC_CLASSES],[dict(zip(['Sequence Name',*v.DMC_CLASSES],r)) for r in [('a',0,1,0,0,0),('b',0,0,0,0,1),('c',0,0,0,1,0)]])
            b.write_table(gs,['seq_name'],[{'seq_name':x} for x in ['b|provirus_1_2','b|provirus_3_4','c']])
            selection=p/'selection.tsv'
            b.collect(Args(reports=[str(report)],predictions=[str(pred)],genomad_reports=[str(gs)],min_viral_fraction=.5,bins=p/'native',report=selection))
            _, rows=b.read_table(selection)
            selected=[r for r in rows if r['Selected']=='True']
            self.assertEqual(len(selected),2)
            self.assertEqual({r['Name'] for r in selected},{'S_metabat2_bin.1','S_comebin_bin.1'})
            for r in selected:
                self.assertEqual([r[c] for c in ['DeepMicroClass_viral_contig_count','geNomad_viral_contig_count','Both_viral_contig_count']],['2','2','1'])
            b.merge(Args(report=selection,bins=p/'joined',fasta=p/'all.fa',inventory=p/'inventory',layout=p/'layout',separator_length=3))
            self.assertEqual(b.read_fasta(p/'all.fa')[0][1],'ACGNNNNTTTTNNNGG')
            _, inv=b.read_table(p/'inventory')
            self.assertEqual(inv[0]['Inserted_N_bases'],'6')
            self.assertEqual(inv[0]['Native_length_bp'],'10')
            _, layout=b.read_table(p/'layout')
            self.assertEqual([r['Start_1based'] for r in layout[:3]],['1','8','15'])
            names=[r['Name'] for r in selected]
            b.write_table(p/'checkv',b.CHECKV_FIELDS,[{**dict.fromkeys(b.CHECKV_FIELDS,'NA'),'contig_id':n} for n in names])
            b.write_table(p/'tax',['seq_name','lineage','n_genes_with_taxonomy'],[{'seq_name':names[0],'lineage':'Virus','n_genes_with_taxonomy':3}])
            b.write_table(p/'summary',['seq_name','virus_score'],[])
            (p/'clusters').write_text(names[0]+'\t'+','.join(names)+'\n')
            b.statistics(Args(report=selection,inventory=p/'inventory',checkv=p/'checkv',taxonomy=p/'tax',summary=p/'summary',clusters=p/'clusters',output=p/'stats'))
            fields, stats=b.read_table(p/'stats')
            self.assertEqual(len(stats),2)
            self.assertEqual(stats[0]['Cluster_size'],'2')
            self.assertIn('Hard_fraction_viral',fields)
            self.assertFalse(any('correction' in x.lower() for x in fields))

    def test_empty_tools_and_clustering(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp); (p/'all.fa').touch()
            b.annotate(Args(command='checkv',fasta=p/'all.fa',work=p/'checkv'))
            b.annotate(Args(command='genomad',fasta=p/'all.fa',work=p/'genomad',taxonomy=p/'tax',summary=p/'sum'))
            b.cluster(Args(fasta=p/'all.fa',blast=p/'blast',ani=p/'ani',clusters=p/'clusters',representatives=p/'rep',names=p/'names'))
            self.assertEqual((p/'rep').read_text(),'')
            self.assertEqual(b.read_table(p/'checkv/quality_summary.tsv')[1],[])

    def test_cluster_chooses_checkv_quality_representative(self):
        from unittest.mock import patch
        import subprocess
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            (p/'all.fa').write_text('>long\n'+'A'*100+'\n>best\n'+'A'*90+'\n')
            b.write_table(p/'checkv', ['contig_id','checkv_quality','completeness'], [
                dict(contig_id='long',checkv_quality='Low-quality',completeness=30),
                dict(contig_id='best',checkv_quality='High-quality',completeness=95)])
            original_run=subprocess.run
            def run(command, **kwargs):
                if command[0]=='blastn':
                    (p/'blast').write_text('long\tbest\t100\t90\t0\t0\t1\t90\t1\t90\t1e-20\t100\t100\t90\n')
                    return
                return original_run(command, **kwargs, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            args=Args(fasta=str(p/'all.fa'), checkv=str(p/'checkv'), blast=str(p/'blast'), ani=str(p/'ani'),
                      clusters=str(p/'clusters'), representatives=str(p/'rep'), names=str(p/'names'),
                      threads=1, min_ani=95, min_tcov=85, min_qcov=0)
            with patch.object(b.subprocess, 'run', side_effect=run):
                b.cluster(args)
            self.assertEqual((p/'names').read_text(),'best\n')
            self.assertEqual((p/'clusters').read_text(),'best\tbest,long\n')
            self.assertEqual(b.read_fasta(p/'rep'), [('best','A'*90)])

    def test_contig_scores_and_parent(self):
        predictions={'a':dict(zip(v.DMC_CLASSES,['0','.7','0','0','.3']))}
        self.assertEqual(v.deepmicroclass_scores('a',predictions)['DeepMicroClass EukaryoteVirus'],'.7')
        self.assertEqual(v.deepmicroclass_scores('a|provirus_1_200',predictions)['DeepMicroClass source contig'],'a')
        self.assertEqual(v.deepmicroclass_scores('missing',predictions)['DeepMicroClass EukaryoteVirus'],'NA')

if __name__=='__main__': unittest.main()
