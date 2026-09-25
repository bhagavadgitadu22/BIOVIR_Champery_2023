import csv
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace as Args

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow/scripts'))
import collect_viral_bins as b
from merge_viral_bins import merge
from build_binned_viral_statistics import statistics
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
            merge(Args(report=selection,bins=p/'joined',fasta=p/'all.fa',inventory=p/'inventory',layout=p/'layout',separator_length=3))
            self.assertEqual(b.read_fasta(p/'all.fa')[0][1],'ACGNNNNTTTTNNNGG')
            _, inv=b.read_table(p/'inventory')
            self.assertEqual(inv[0]['Inserted_N_bases'],'6')
            self.assertEqual(inv[0]['Native_length_bp'],'10')
            _, layout=b.read_table(p/'layout')
            self.assertEqual([r['Start_1based'] for r in layout[:3]],['1','8','15'])
            names=[r['Name'] for r in selected]
            b.write_table(p/'checkv',['contig_id','checkv_quality'],[{'checkv_quality':'Low-quality','contig_id':n} for n in names])
            b.write_table(p/'tax',['seq_name','lineage','n_genes_with_taxonomy'],[{'seq_name':names[0],'lineage':'Virus','n_genes_with_taxonomy':3}])
            b.write_table(p/'summary',['seq_name','virus_score'],[])
            (p/'clusters').write_text(names[0]+'\t'+','.join(names)+'\n')
            statistics(Args(report=selection,inventory=p/'inventory',checkv=p/'checkv',taxonomy=p/'tax',summary=p/'summary',clusters=p/'clusters',output=p/'stats'))
            fields, stats=b.read_table(p/'stats')
            self.assertEqual(len(stats),2)
            self.assertEqual(stats[0]['Cluster_size'],'2')
            self.assertIn('Hard_fraction_viral',fields)
            self.assertFalse(any('correction' in x.lower() for x in fields))

    def test_contig_scores_and_parent(self):
        predictions={'a':dict(zip(v.DMC_CLASSES,['0','.7','0','0','.3']))}
        self.assertEqual(v.deepmicroclass_scores('a',predictions)['EukaryoteVirus'],'.7')
        self.assertEqual(v.deepmicroclass_scores('a|provirus_1_200',predictions)['DeepMicroClass source contig'],'a')
        self.assertEqual(v.deepmicroclass_scores('missing',predictions)['EukaryoteVirus'],'NA')

if __name__=='__main__': unittest.main()
