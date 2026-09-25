import csv
import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'workflow/scripts'))
import build_viral_detection_report as report
import build_viral_statistics as stats
from collect_viral_bins import write_table, read_table


class ViralDetectionReport(unittest.TestCase):
    def test_union_boundary_parent_provirus_and_taxonomic_markers(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            fields=['Sequence Name',*stats.DMC_CLASSES]
            write_table(p/'pred',fields,[dict(zip(fields,r)) for r in [
                ('exact',.5,.25,0,0,.25), ('below',.6,.2,0,0,.2),
                ('parent',.9,.05,0,0,.05), ('both',0,.6,0,0,.4)]])
            write_table(p/'summary',['seq_name'],[{'seq_name':n} for n in ['parent|provirus_1_20','parent|provirus_30_50','both','genomad_only']])
            write_table(p/'taxonomy',['seq_name','lineage','n_genes_with_taxonomy'],[
                {'seq_name':'parent','lineage':'Viruses;Parent','n_genes_with_taxonomy':7},
                {'seq_name':'parent|provirus_1_20','lineage':'Viruses;Region','n_genes_with_taxonomy':2}])
            report.build([p/'pred'],p/'summary',p/'taxonomy',p/'out')
            fields, rows=read_table(p/'out'); rows={r['Contig']:r for r in rows}
            self.assertEqual(set(rows),{'exact','parent','both','genomad_only'})
            self.assertEqual(rows['exact']['DeepMicroClass_detected'],'True')
            self.assertEqual(rows['parent']['geNomad provirus'],'Yes')
            self.assertEqual(rows['parent']['geNomad taxonomic markers'],'7')
            self.assertEqual(rows['parent']['geNomad taxonomy'],'Viruses;Parent')
            self.assertEqual(rows['genomad_only']['EukaryoteVirus'],'NA')
            self.assertEqual(rows['exact']['geNomad taxonomic markers'],'0')
            self.assertEqual(rows['both']['geNomad provirus'],'No')
            self.assertTrue(set(stats.DMC_CLASSES) <= set(fields))
            self.assertEqual(fields, report.COLUMNS)
            self.assertNotIn("DeepMicroClass source contig", fields)
            self.assertEqual([rows["exact"][c] for c in stats.DMC_CLASSES], ["0.5", "0.25", "0", "0", "0.25"])

    def test_contig_statistics_provirus_taxonomy_and_scores(self):
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp); name='parent|provirus_1_20'
            write_table(p/'checkv',['contig_id','contig_length'],[dict(contig_id=name,contig_length=20)])
            write_table(p/'summary',['seq_name','coordinates','taxonomy'],[dict(seq_name=name,coordinates='1-20',taxonomy='Viruses;Region')])
            write_table(p/'tax',['seq_name','lineage','n_genes_with_taxonomy'],[dict(seq_name=name,lineage='Viruses;Region',n_genes_with_taxonomy=2)])
            fields=['Sequence Name',*stats.DMC_CLASSES]
            write_table(p/'pred',fields,[dict(zip(fields,['parent',.7,.1,0,0,.2]))])
            (p/'clusters').write_text(name+'\t'+name+'\n')
            for f in ('concat','dtr'):
                (p/f).write_text('contig_id,status,original_length,corrected_length\n'+name+',unchanged,20,20\n')
            argv=['build_viral_statistics.py','--checkv',str(p/'checkv'),'--genomad-summary',str(p/'summary'),
                  '--genomad-taxonomy',str(p/'tax'),'--concatemer-report',str(p/'concat'),'--dtr-report',str(p/'dtr'),
                  '--clusters',str(p/'clusters'),'--output',str(p/'out'),'--deepmicroclass',str(p/'pred')]
            with patch.object(sys,'argv',argv): stats.main()
            fields, rows=read_table(p/'out')
            self.assertEqual(fields, stats.COLUMNS)
            self.assertEqual(rows[0]["DeepMicroClass source contig"], "parent")
            self.assertEqual(rows[0]['geNomad provirus'],'Yes')
            self.assertEqual(rows[0]['geNomad taxonomic markers'],'2')
            self.assertEqual(rows[0]['geNomad taxonomy'],'Viruses;Region')
            self.assertEqual(rows[0]['ProkaryoteVirus'],'0.2')

    def test_marker_count_cannot_silently_disappear(self):
        self.assertEqual(stats.taxonomy_markers({}),0)
        with self.assertRaises(KeyError): stats.taxonomy_markers({'lineage':'Viruses'})

if __name__=='__main__': unittest.main()
