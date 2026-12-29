from pathlib import Path
import unittest
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import strain_support as s

class Dual(unittest.TestCase):
    def setUp(self):
        self.t={'1':{'lineage':'plants'},'2':{'lineage':'plants'}}
        self.row=dict(taxid='1',length='580',status='candidate',best='1',identity='0.992',coverage='0.96',
                      opposing='0',dna_sites='0,1,3,6,7',thirds='000111222',aa_sites='0,2,6')
    def decision(self,a=None,b=None,lineage='plants',dual=True):
        return s.joint(a or self.row,b or self.row,lineage,{'1'} if dual else set(),self.t)
    def test_more_identical_strain_can_qualify(self):
        self.assertEqual(self.decision(b=dict(self.row,identity='0.98'))[:5],('','','','1','cross_strain'))
    def test_not_one_strain_twice(self):
        self.assertFalse(self.decision(dual=False)[3])
    def test_cross_species_veto(self):
        self.assertEqual(self.decision(a=dict(self.row,identity='1'),b=dict(self.row,taxid='2'))[3],'')
    def test_lineage_veto(self):
        self.assertFalse(self.decision(lineage='animals')[3])
    def test_review_only(self):
        a=dict(self.row,identity='1')
        self.assertEqual(self.decision(a,a,'')[:4],('','','',''))
    def test_strict_singleton(self):
        a=dict(self.row,identity='1')
        self.assertEqual(self.decision(a,a,dual=False)[:4],('1',)*4)
    def test_insufficient_shared_markers(self):
        self.assertFalse(self.decision(b=dict(self.row,dna_sites='2,4,5,8'))[3])
    def test_frame_conflict(self):
        self.assertFalse(self.decision(b=dict(self.row,aa_sites='0,2,14'))[3])
        self.assertFalse(self.decision(b=dict(self.row,aa_sites='0,1,2,3'))[3])
    def test_divergence(self):
        self.assertFalse(self.decision(b=dict(self.row,identity='.9699'))[3])
    def test_rival(self):
        self.assertFalse(self.decision(b=dict(self.row,opposing='1'))[3])
    def test_ambiguity(self):
        self.assertFalse(self.decision(a=dict(self.row,identity='1'),b=dict(self.row,status='close_competitor',taxid=''))[3])
    def test_panel_identity(self):
        a=dict(taxid='1',genus='A',lineage='plants',strain='a',biosample='a1',assembly='x')
        b=dict(a,taxid='2',strain='b',biosample='b1',assembly='z')
        c=dict(a,strain='c',biosample='a2',assembly='y')
        def panel(v,h):return dict(species={'1':v,'2':b},sequences={'1':h,'2':'constant'})
        first=panel(a,'A')
        self.assertEqual(s.compatible(first,panel(c,'B')),{'1'})
        for k in ('assembly','strain','biosample','lineage','taxid'):
            changed=a[k] if k in ('assembly','strain','biosample') else 'other'
            with self.assertRaises(ValueError):s.compatible(first,panel(dict(c,**{k:changed}),'B'))
        with self.assertRaises(ValueError):s.compatible(first,panel(c,'A'))
    def test_translation(self):
        self.assertEqual(s.translate('ATGAAAGGTTAA'),'MKG*')
        self.assertEqual(s.translate('NNN'),'X')
