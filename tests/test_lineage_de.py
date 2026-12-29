from pathlib import Path
import tempfile
import unittest
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import lineage_de as L

class Tree:
    def ancestor(self,t,rank):
        if t==0:return None
        return t if rank=='genus' else 3
    def label(self,t):return 'group'

class Taxonomy(unittest.TestCase):
    def test_family_agrees_without_genus(self):
        self.assertEqual(L.rank_call(Tree(),[1,2],'genus',.99,99)[0],'')
        self.assertEqual(L.rank_call(Tree(),[1,2],'family',.99,99)[0],'3')
    def test_missing_rank(self):
        self.assertEqual(L.rank_call(Tree(),[1,0],'family',1.,100)[0],'')
    def test_rank_limits(self):
        self.assertEqual(L.rank_call(Tree(),[2],'genus',.95,94)[0],'')
        self.assertEqual(L.rank_call(Tree(),[2],'genus',.96,0)[0],'2')
        self.assertEqual(L.rank_call(Tree(),[2],'family',0,82)[0],'3')
        self.assertEqual(L.rank_call(Tree(),[2],'class',0,59)[0],'')
    def test_review_never_promoted(self):
        for ch in ['recovery_only','coding','unresolved']:
            r=dict(transcript_id='q',channel=ch,expanded='unresolved',recovery_only='group' if ch=='recovery_only' else '')
            result=dict(zip(L.FIELDS,L.refine(r,{},{},[2],Tree())))
            self.assertTrue(all(not result[k] for k in L.RANKS))
    def test_saturation(self):
        r=dict(transcript_id='q',channel='primary',expanded='group',recovery_only='')
        x={'info:nt_state':'reporting_limit'}
        result=dict(zip(L.FIELDS,L.refine(r,x,x,[2],Tree())))
        self.assertEqual(result['family_reason'],'saturated')
    def test_veto(self):
        r=dict(transcript_id='q',channel='primary',expanded='group',recovery_only='')
        x={'info:nt_state':'no_alignment','call:combined':'another'}
        result=dict(zip(L.FIELDS,L.refine(r,x,x,[2],Tree())))
        self.assertEqual(result['class_reason'],'lineage_conflict')

class Tests(unittest.TestCase):
    def test_step_up(self):
        a=L.adjust([{'p':p,'lfc':'1'} for p in ('NA','0.2','0.01','0.01','0.1')])
        self.assertEqual(a[0],'NA')
        self.assertAlmostEqual(a[1],.2)
        self.assertAlmostEqual(a[2],.02)
        self.assertAlmostEqual(a[3],.02)
        self.assertAlmostEqual(a[4],.4/3)
    def test_nonfinite(self):
        for p in ['-0.1','2','nan','inf']:
            with self.assertRaises(ValueError):L.adjust([dict(p=p,lfc='0')])
    def test_pooled(self):
        with tempfile.TemporaryDirectory() as t:
            d=Path(t)
            (d/'groups.tsv').write_text('group\tfitted\n4\t1\n6\t1\n')
            (d/'tests.tsv').write_text('id\tgroup\tcontrast\tmethod\tlfc\tp\tadj\na\t4\ty\tWald\t2\t0.03\t0.03\nb\t6\ty\tWald\t1\t0.4\t0.4\n')
            L.results(d,'exploratory','class',d,'base')
            rows=list(L.table(d/'de.tsv'))
            self.assertEqual(rows[0]['significant'],'0')
            self.assertAlmostEqual(float(rows[0]['report_bh']),.06)
    def test_channel_and_missing_target(self):
        with tempfile.TemporaryDirectory() as t:
            d=Path(t)
            def row(k,g):
                r=dict.fromkeys(L.FIELDS,'')
                r.update(id=k,channel='primary',lineage='group',genus=g,genus_reason='dna')
                return r
            a,b=row('q','8'),row('w','9')
            def build():
                L.write_tsv(d/'assignments.tsv',L.FIELDS,[a.values(),b.values()])
                L.save(d/'run.json',dict(output=L.digest(d/'assignments.tsv'),version=L.VERSION,queries=2))
            build()
            self.assertEqual([r[2] for r in L.labels(d,'genus','focal',8)],['8',''])
            self.assertEqual([r[2] for r in L.labels(d,'genus','exploratory',None)],['8','9'])
            for mode,k in [('focal',None),('exploratory',8),('focal',55)]:
                with self.assertRaises(ValueError):list(L.labels(d,'genus',mode,k))
            b.update(channel='recovery_only',recovery_only='group')
            build()
            with self.assertRaises(ValueError):list(L.labels(d,'genus','exploratory',None))
            (d/'assignments.tsv').write_text('altered')
            with self.assertRaises(ValueError):list(L.labels(d,'genus','exploratory',None))
    def test_quantification(self):
        with tempfile.TemporaryDirectory() as t:
            d=Path(t)
            s=d/'samples.tsv'
            s.write_text('sample\tcondition\ns1\tbase\ns2\ty\n')
            for k,n in [('s1','3.5'),('s2','4.5')]:
                (d/k).mkdir()
                (d/k/'quant.sf').write_text(f'Name\tLength\tEffectiveLength\tTPM\tNumReads\nq\t200\t101\t1\t{n}\n')
            L.matrices(s,d,d/'out')
            self.assertEqual(list(L.table(d/'out/NumReads.tsv')),[{'id':'q','s1':'3.5','s2':'4.5'}])
            for wrong in ('101\t1\t-1','nan\t1\t5'):
                (d/'s1/quant.sf').write_text('Name\tLength\tEffectiveLength\tTPM\tNumReads\nq\t200\t'+wrong+'\n')
                with self.assertRaises(ValueError):L.matrices(s,d,d/'reject')
            (d/'s2/quant.sf').write_text('Name\tLength\tEffectiveLength\tTPM\tNumReads\nq\t251\t111\t4\t5\n')
            (d/'s1/quant.sf').write_text('Name\tLength\tEffectiveLength\tTPM\tNumReads\nq\t200\t111\t4\t5\n')
            with self.assertRaises(ValueError):L.matrices(s,d,d/'reject')
if __name__=='__main__':unittest.main()
