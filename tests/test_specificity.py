from pathlib import Path
import random
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import specificity as sp

class Specificity(unittest.TestCase):
    def setUp(self):
        self.s=''.join(random.Random(908).choices('ACGT',k=620))
        self.tiles=sp.tiles(self.s)
        self.row=dict(channel='primary',expanded='green_plants',species_taxid='8',
                      length_nt='300',identity='0.998',coverage='0.950')
    def evaluate(self,refs):
        return sp.assess(8,self.tiles,sp.memberships(refs,[w for _,w in self.tiles]))

    def test_cli(self):
        import subprocess
        command=[sys.executable,'-B',Path(sp.__file__).with_name('classify.py'),'--version']
        self.assertEqual(subprocess.check_output(command,text=True).strip(),__import__("strain_support").VERSION)
    def test_strand(self):
        self.assertEqual(sp.tiles(sp.reverse(self.s)),self.tiles)
        self.assertEqual(self.evaluate([(8,sp.reverse(self.s))]),('panel_supported',9,3,0))
    def test_shared(self):
        self.assertEqual(self.evaluate([(8,self.s),(7,sp.reverse(self.s))]),('insufficient_markers',0,0,0))
    def test_paralogs_do_not_multiply(self):
        self.assertEqual(self.evaluate([(8,self.s)]*3),('panel_supported',9,3,0))
    def test_ends_required(self):
        self.assertEqual(self.evaluate([(8,self.s[:415])]),('insufficient_markers',6,2,0))
    def test_exclusive_rival(self):
        self.assertEqual(self.evaluate([(8,self.s[:565]),(7,self.s[565:])])[0],'rival_window')
    def test_short_low_complexity_ambiguous(self):
        for s in [self.s[:299],'ACGT'*120,self.s+'N']:
            self.assertFalse(sp.tiles(s))
    def test_repeat_junction_alone_insufficient(self):
        # A tandem repeat can contain a unique junction but cannot pass on that alone.
        windows=sp.tiles(self.s*2)
        self.assertLessEqual(len(windows),1)
        index=sp.memberships([(8,self.s*2)],[w for _,w in windows])
        self.assertEqual(sp.assess(8,windows,index)[0],'insufficient_markers')
    def test_channels(self):
        for ch in ['recovery_only','coding','unresolved']:
            self.assertTrue(sp.screen(dict(self.row,channel=ch)))
        self.assertTrue(sp.screen(dict(self.row,expanded='unresolved')))
    def test_boundaries(self):
        self.assertFalse(sp.screen(self.row))
        for key,val in [('length_nt','299'),('identity','0.99799'),('coverage','.94999')]:
            self.assertTrue(sp.screen(dict(self.row,**{key:val})))
    def test_empty(self):
        self.assertEqual(sp.memberships([],[]),{})
        self.assertEqual(sp.assess(1,[],{}),('insufficient_markers',0,0,0))
