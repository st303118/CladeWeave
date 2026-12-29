from pathlib import Path
import json,sys,unittest
src=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(src/'community/mixtures'))
from evaluate import focal,stats,gate,PLAN
from audit_panel import scanner
from records import locus
from make import read

class Mixture(unittest.TestCase):
    def test_offset_match(self):
        for n in [30,42,180]:
            peptide=('ACGTA'*n)[:n]
            exact=scanner({peptide})
            for i in range(101):self.assertTrue(exact('X'*i+peptide+'X'*3))
            self.assertFalse(exact(peptide[:-1]))
    def test_parse_locus(self):
        self.assertEqual(locus('[locus_tag=xyz] [db_xref=GeneID:1743]'),'1743')
        self.assertEqual(locus('a [locus_tag=TEST_42]'),'TEST_42')
        self.assertFalse(locus('a partial description'))
    def test_priorities(self):
        a=[dict(group=x,primary=y) for x,y in [('a','a'),('a','unresolved'),('b','b'),('outside','a')]]
        self.assertEqual(stats(a,'primary'),[4,3,3,2,1,1,66.6667,66.6667])
        self.assertEqual(focal(a,'primary','a'),[2,2,1,1,50,50])
        self.assertEqual(focal(a,'primary','c'),[0,0,0,0,'',''])
    def test_design(self):
        p=json.loads(PLAN.read_text())
        taxa=list(read(PLAN.with_name('sources.tsv')))
        self.assertEqual(len(set(r['taxid'] for r in taxa)),15)
        for key,n in p['mix_n'].items():
            self.assertEqual(sum(int(r[key]) for r in taxa),n)
            self.assertEqual(sum(int(r[key]) for r in taxa if r['group']==p['target']),p['focal_n'][key])
        self.assertEqual(sum(int(r['paired']) for r in taxa),600)
    def test_recovery_not_counted(self):
        p=json.loads(PLAN.read_text())
        rows=[dict(sample=k,group='Rhodophyta' if i<p['focal_n'][k] else 'animals',primary='unresolved',
                   original='unresolved',recovery_only='Rhodophyta') for k,n in p['mix_n'].items() for i in range(n)]
        self.assertFalse(gate(rows,p)['rare_support'])
        for r in rows:r['original']=r['primary']=r['group']
        self.assertTrue(all(gate(rows,p).values()))
        rows[-1]['primary']='Rhodophyta'
        self.assertFalse(gate(rows,p)['no_absent_false_calls'])
    def test_precision_empty(self):
        self.assertEqual(stats([{'group':'outside','primary':'unresolved'}],'primary'),[1,0,0,0,0,1,'',''])
