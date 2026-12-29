"""Regression checks on the field scoring rules, isolated from other benchmark imports."""
import subprocess
from pathlib import Path
import sys
import unittest

class FieldBenchmark(unittest.TestCase):
    def example(self,code):
        root=Path(__file__).resolve().parents[1]/'community/field'
        subprocess.run([sys.executable,'-B','-c','from evaluate_field import *\n'+code],
                       cwd=root,check=True)
    def test_no_reference_rank(self):
        self.example("""
ref=unique(E/'labels.tsv')
k=next(k for k,r in ref.items() if r['lineage']=='alveolates' and not r['phylum'])
r=dict(ref[k],lineage='green_plants',phylum='3041',channel='primary')
a,*scoreset=compare_group('demo','all',[k],ref,{k:r})
s=next(x for x in scoreset if x['rank']=='phylum')
assert s['no_label']==s['no_label_broad_conflict']==1 and s['comparable']==0 and s['fraction_agree']=='NA'
""")
    def test_recovery_cannot_supply_a_rank(self):
        self.example("""
r=next(r for r in read(BASE/'assignments.tsv') if r['channel']=='recovery_only')
check_channels({'x':r})
for k in de.RANKS:
    try:check_channels({'x':dict(r,**{k:'3041'})})
    except ValueError:continue
    raise AssertionError('leaked recovery')
""")
    def test_missing_class_is_distinct_from_missing_label(self):
        self.example("""
x={'a':{'class':'33836'},'b':{'class':''},'c':{'class':'3166'}}
p=dict(subsets(x,{'3166'}))
assert p['class_absent']==['a'] and p['class_unknown']==['b'] and p['class_present']==['c']
""")
    def test_mask_never_invents_a_reference_class(self):
        self.example("""
before=references('ocean')
after=references('omit')
assert before-after=={'33836','75966'} and not after-before
""")
