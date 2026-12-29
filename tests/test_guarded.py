from pathlib import Path
import sys,unittest,tempfile
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import guarded as g
import guard_profile as profile
from guarded import de

class Tree:
    def label(self,t):
        return 'target' if t!=9 else 'other'
    def ancestor(self,t,k):
        return {'genus':t,'family':10,'order':11,'class':12,'phylum':None}[k]

def mock(taxa='1',dna=.94,aa=90):
    t=Tree()
    r=dict(id='test',channel='primary',lineage='target',recovery_only='',competitors=taxa,dna_identity=dna,protein_percent=aa)
    for k in de.RANKS:
        r[k],r[k+'_reason']=de.rank_call(t,[int(i) for i in taxa.split(';')],k,dna,aa)
    return r

class Guard(unittest.TestCase):
    def test_missing_rank(self):
        a,_,_=g.protect(mock(),Tree())
        self.assertEqual((a['class'],a['phylum'],a['order']),('12','',''))
    def test_distinct_genera(self):
        a,n,_=g.protect(mock('1;2'),Tree())
        self.assertEqual((n,a['order'],a['family'],a['genus']),(2,'11','',''))
        self.assertFalse(g.protect(mock('1;1'),Tree())[0]['order'])
    def test_conflict(self):
        a,_,_=g.protect(mock('1;9',1,100),Tree())
        self.assertEqual(a['channel'],'unresolved')
        self.assertFalse(any(a[k] for k in de.RANKS))
    def test_no_protein_genus(self):
        self.assertFalse(g.protect(mock('1',0,100),Tree())[0]['genus'])
        self.assertEqual(g.protect(mock('1',.99,0),Tree())[0]['genus'],'1')
    def test_cannot_add(self):
        a=mock('1',1,100)
        a['class']=''
        b=g.protect(a,Tree())[0]
        self.assertFalse(any(b[k] for k in de.RANKS))
    def test_bad_identity(self):
        with self.assertRaises(ValueError):g.protect(mock('1',float('nan')),Tree())
    def test_keep_recovery(self):
        for channel in ('coding','unresolved','recovery_only'):
            r=mock('1',0,0)
            r.update(channel=channel,lineage='unresolved',recovery_only='target' if channel=='recovery_only' else '')
            self.assertEqual(g.protect(r,Tree())[0],r)
            r['order']='11'
            with self.assertRaises(ValueError):g.protect(r,Tree())
    def test_profile_validation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            with self.assertRaises(ValueError):profile.profile(root,root/'o','focal',None)
            with self.assertRaises(ValueError):profile.profile(root,root/'o','exploratory','algae')
    def test_not_self_promoted(self):
        for dna in (.8,.84,.88,.93,.96,.99):
            for aa in (0,55,60,72,89,95,100):
                r=mock('1;2',dna,aa)
                b=g.protect(r,Tree())[0]
                self.assertTrue(all(not b[k] or b[k]==r[k] for k in de.RANKS))
