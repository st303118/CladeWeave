import unittest
from pathlib import Path
import sys
import tempfile
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import sensitive
from envrna import run


def row(**changes):
    r=dict(tier='tentative',decision='limited_single_source',candidate='groupA',
           near_groups='groupA',protein_call='groupA',reason='consistent_group',
           compartment_keyword='0',nt_call='no_hit',nt_state='no_alignment',
           nt_group_window='',pident='35',aligned_aa='100',query_coverage='0.65',
           protein_coverage='0.50',evalue='1e-20')
    r.update(changes)
    return {'info:'+k:str(v) for k,v in r.items()}


class Sensitivity(unittest.TestCase):
    def test_long_boundaries(self):
        self.assertEqual(sensitive.recovery(row()),'extended_alignment')
        for k,v in dict(pident=34.99,aligned_aa=99,query_coverage=.64999,
                        protein_coverage=.4999,evalue=1.01e-20).items():
            self.assertFalse(sensitive.recovery(row(**{k:v})),k)

    def test_short_boundaries(self):
        settings=dict(pident=50,aligned_aa=40,query_coverage=.7,protein_coverage=.09,evalue=1e-9)
        self.assertEqual(sensitive.recovery(row(**settings)),'short_fragment')
        self.assertEqual(sensitive.recovery(row(**dict(settings,aligned_aa=59))),'short_fragment')
        for k,v in [('pident',49.99),('aligned_aa',39),('aligned_aa',60),
                    ('query_coverage',.6999),('evalue',1.01e-9)]:
            self.assertFalse(sensitive.recovery(row(**dict(settings,**{k:v}))),k)

    def test_veto(self):
        for k,v in [('tier','supported'),('tier','unresolved'),('tier','corroborated'),
                    ('candidate',''),('protein_call','mixed'),('reason','outside_group_map'),
                    ('decision','disjoint_segments'),('nt_call','mixed'),('nt_state','weak_tie'),
                    ('nt_group_window','B'),('near_groups','groupA;B'),('compartment_keyword','1')]:
            self.assertFalse(sensitive.recovery(row(**{k:v})),k)
        self.assertEqual(sensitive.recovery(row(nt_call='unresolved',nt_state='limited_alignment',
                                               nt_group_window='groupA')),'extended_alignment')

    def test_invalid(self):
        for k,v in dict(evalue=-1,pident='nan',query_coverage=1.2,aligned_aa='1.5',
                        protein_coverage='inf').items():
            with self.assertRaises(ValueError):sensitive.recovery(row(**{k:v}))

    def test_independent_of_sample_and_name(self):
        r=row()
        r['fragments:library']='999999'
        for k in ('protein_call','candidate','near_groups'):r['info:'+k]='another_lineage'
        self.assertEqual(sensitive.recovery(r),sensitive.recovery(row()))

    def test_invented_recovery(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)
            (p/'in.fa').write_text('>a\nACGT\n')
            (p/'in.tsv').write_text('transcript_id\tlength_nt\tcall:sensitive\tinfo:tier\tinfo:candidate\tinfo:baseline\tinfo:recovery\na\t4\tA\tunresolved\t\tunresolved\tshort_fragment\n')
            with self.assertRaises(ValueError):run(p/'in.fa',p/'out','exploratory',p/'in.tsv')
            self.assertFalse((p/'out').exists())
