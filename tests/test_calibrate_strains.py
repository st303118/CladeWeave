from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import calibrate_strains as c

class Eligibility(unittest.TestCase):
    def fixture(self):
        meta={'1':{'genus':'G'},'2':{'genus':'G'}}
        truth={str(i):dict(genus='G',region='intact',species='1' if i<20 else '3') for i in range(220)}
        rows=[dict(id=i,first='1' if r['species']=='1' else '',screened='1' if r['species']=='1' else '') for i,r in truth.items()]
        return meta,truth,rows
    def test_one_error_blocks(self):
        meta,t,r=self.fixture()
        r[150]['screened']='1'
        v=c.assess(meta,t,r)
        self.assertFalse(v['screened']['1']['eligible'])
        self.assertTrue(v['first']['1']['eligible'])
    def test_no_calibration(self):
        meta,t,r=self.fixture()
        t['23']['genus']='diff'
        self.assertFalse(c.assess(meta,t,r)['screened']['1']['eligible'])
    def test_insufficient_support(self):
        meta,t,r=self.fixture()
        r[0]['screened']=''
        self.assertFalse(c.assess(meta,t,r)['screened']['1']['eligible'])
    def test_duplicate(self):
        meta,t,r=self.fixture()
        with self.assertRaises(ValueError):c.assess(meta,t,r+[r[0]])
    def test_exclusion(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)
            (p/'A').write_text('>x\nACTG\n>y\nACTC\n')
            (p/'B').write_text('>z\nCAGT\n')
            self.assertEqual(c.shared_ids(p/'A',p/'B'),{'x'})
    def test_recovery(self):
        meta,t,r=self.fixture()
        rule={'counts':c.assess(meta,t,r)}
        q=dict(r[0],expanded='unresolved',channel='recovery_only',recovery_only='green_plants')
        with self.assertRaises(ValueError):c.filter_calls(q,rule)
    def test_unseen(self):
        meta,t,r=self.fixture()
        rule={'counts':c.assess(meta,t,r)}
        q=dict(first='9',screened='9',expanded='plants',channel='primary',recovery_only='')
        self.assertEqual(c.filter_calls(q,rule),['',''])
