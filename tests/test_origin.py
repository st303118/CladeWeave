import csv
from pathlib import Path
from unittest.mock import patch
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import origin as o

CDS='ATG'+'GCT'*99+'TGA'
SEQ='CCC'*80+CDS+'CCC'*40
REV=SEQ.translate(str.maketrans('ACGT','TGCA'))[::-1]

def example():
    b={'call:combined':'unresolved','info:compartment_keyword':'0','info:reason':'short_or_low_coverage',
       'info:decision':'insufficient_evidence','info:near_groups':'target','info:nt_state':'no_alignment',
       'info:candidate':''}
    h=dict(lineage='target',bitscore='190',qstart='241',qend='540',qframe='1',length='100',pident='60',
           evalue='1e-26',send='100',sstart='1',slen='110')
    return b,h

class Coding(unittest.TestCase):
    def test_reading_frame(self):
        self.assertEqual(o.best_orf(SEQ),(1,240,540))
        self.assertEqual(o.best_orf(REV),(-1,240,540))
        self.assertEqual(o.best_orf('A'+SEQ),(2,241,541))
    def test_partials(self):
        self.assertIsNone(o.best_orf(CDS[:-3]))
        self.assertIsNone(o.best_orf(CDS[3:]))
        self.assertIsNone(o.best_orf(CDS*2))
        self.assertIsNone(o.best_orf(CDS+'N'))
    def test_coverage(self):
        b,h=example()
        self.assertEqual(o.coding_pass(SEQ,b,[h])[0],'target')
        self.assertEqual(o.coding_pass(REV,b,[dict(h,qframe='-1',qstart='423',qend='124')])[0],'target')
    def test_competition(self):
        b,h=example()
        for change in (dict(lineage=''),dict(lineage='other'),dict(qstart='240'),dict(qframe='2'),
                       dict(slen='500'),dict(length='59'),dict(pident='49.999'),dict(evalue='1e-11')):
            self.assertIsNone(o.coding_pass(SEQ,b,[h,dict(h,**change)]))
        for key,val in [('compartment_keyword','1'),('nt_state','weak_tie'),('near_groups','target;other'),
                        ('decision','competing_hits'),('candidate','other')]:
            self.assertIsNone(o.coding_pass(SEQ,{**b,'info:'+key:val},[h]))

class Anchors(unittest.TestCase):
    def call(self,hits=(),primary='group'):
        refs={'N1':('a',1,500),'N2':('b',2,500)}
        lookup={j:dict(lineage='group') for j in (1,2)}
        return o.species_decision(hits,refs,lookup,primary)
    def row(self,tid=1,n=490,score=950,mq=60):
        return ['Q1','500','0','500','+','N'+str(tid),'500','0','500',str(n),'500',str(mq),'AS:i:'+str(score)]
    def test_competitor(self):
        self.assertEqual(self.call([self.row(),self.row(2,score=855)])[1],'close_competitor')
        self.assertEqual(self.call([self.row(),self.row(2,score=854)])[0],'1')
        self.assertEqual(self.call([self.row(),self.row(2)])[0],'')
    def test_weak(self):
        self.assertEqual(self.call()[0],'')
        for row in [self.row(mq=255),self.row(mq=29),self.row(n=484)]:
            self.assertEqual(self.call([row])[0],'')
        self.assertEqual(self.call([self.row()]*101)[0],'')
        self.assertEqual(self.call([self.row()],'unresolved')[0],'')
        self.assertEqual(self.call([self.row()],'another')[0],'')
    def test_no_competitor(self):
        with tempfile.TemporaryDirectory() as td,patch.object(o.nucleotide,'verified',return_value={}):
            p=Path(td)/'ref'
            p.write_text('taxid\tgenus\tlineage\tbiosample\tassembly\n1\tA\tx\ta\ta\n2\tB\ty\tb\tb\n')
            with self.assertRaisesRegex(ValueError,'competitor'):o.species_panel(None,p,p,p)


class Output(unittest.TestCase):
    def test_export_keeps_candidates_separate(self):
        from classify import report
        import json
        from envrna import write_tsv
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)
            fields='transcript_id length_nt expanded primary channel recovery_only species_taxid species_reason'.split()
            rows=[['first',380,'plants','plants','primary','','123','species_candidate'],
                  ['second',380,'unresolved','plants','coding','','123','species_candidate'],
                  ['third',380,'unresolved','unresolved','recovery_only','plants','','no_anchor_hit']]
            write_tsv(p/'catalog.tsv',fields,rows)
            (p/'origin.json').write_text(json.dumps(dict(outputs={'catalog.tsv':o.digest(p/'catalog.tsv')},queries=3,mode='both',target='plants')))
            res=report(p,p/'output')
            self.assertEqual(res['primary'],dict(plants=1,unresolved=2))
            self.assertFalse(res['automatic_species_de'])
            with (p/'output/transcripts.tsv').open() as f:
                data=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual([r['species_candidate_taxid'] for r in data],['','',''])
            self.assertEqual(data[0]['species_status'],'markers_unchecked')
            self.assertEqual([r['recovery_candidate'] for r in data],['','','plants'])
            self.assertEqual([r['coding_candidate'] for r in data],['','plants',''])
            with self.assertRaises(ValueError):report(p,p/'output')
            (p/'catalog.tsv').write_text('changed')
            with self.assertRaises(ValueError):report(p,p/'new')
if __name__=='__main__':unittest.main()
