import csv
import gzip
import json
import random
import shutil
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from confidence import Alignment, alignment, dna, decide
from annotate import run
from taxonomy import Taxonomy
from search import build, parse_header
from nucleotide import verified,records
from envrna import digest

def match(t=4,start=0,end=300,matches=288,score=510):
    return Alignment('XP_1.1',t,start,end,300,'+',score,matches,end-start)

def info(**overrides):
    raw=dict(reason='consistent_group',aligned_aa='100',pident='83',query_start='1',
             query_end='300',taxids='4',query_coverage='1.0',near_groups='A',compartment_keyword='0')
    raw.update(overrides)
    return raw


class Confidence(unittest.TestCase):
    def setUp(self):
        t=TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.d=Path(t.name)
        self.nodes=self.d/'nodes'
        self.nodes.write_text('1|1|root|\n2|1|kingdom|\n3|1|kingdom|\n4|2|genus|\n5|2|genus|\n6|1|genus|\n')
        self.groups=self.d/'groups'
        self.groups.write_text('taxid\tlabel\n2\tA\n3\tB\n')
        self.tree=Taxonomy(self.nodes,None,self.groups)
    def decision(self,hits,p='A',details=None):
        call,d,hit=dna(hits,self.tree)
        return decide(p,details or info(),call,d,hit,self.tree)
    def test_refseq(self):
        self.assertEqual(parse_header('ref|XP_123.1|4 Protein OS=Test')[0],'XP_123.1')
        with self.assertRaises(ValueError):parse_header('ref|XP_123|0 Protein OS=Test')
    def test_both(self):
        self.assertEqual(self.decision([match()]),('A','corroborated','both_strong'))
        self.assertEqual(self.decision([match()],details=info(compartment_keyword='1'))[1],'supported')
        self.assertEqual(self.decision([match()],details=info(query_start='300',query_end='1'))[1],'corroborated')
    def test_nt_alone(self):
        self.assertEqual(self.decision([match()],'no_hit',dict(reason='no_match')),('A','supported','nucleotide_only'))
    def test_conflict(self):
        self.assertEqual(self.decision([match(3)])[1],'unresolved')
        self.assertEqual(self.decision([match(4),match(3,score=469)])[1],'unresolved')
        self.assertEqual(self.decision([match(4),match(6)])[1],'unresolved')
        self.assertEqual(self.decision([match(4)],'mixed')[1],'unresolved')
    def test_disjoint(self):
        self.assertEqual(self.decision([match(4,150,300,146)],details=info(query_end='150',query_coverage='0.5'))[1],'tentative')
    def test_low_identity(self):
        self.assertEqual(self.decision([match(matches=220)],'no_hit',dict(reason='no_match'))[1],'unresolved')
        self.assertEqual(self.decision([],details=info(pident='44'))[1],'tentative')
        self.assertEqual(self.decision([],details=info(pident='44',taxids='4;5'))[1],'supported')
    def test_truncation(self):
        self.assertEqual(dna([match()]*101,self.tree)[1]['state'],'reporting_limit')
    def test_malformed(self):
        row='Q1 300 0 300 + N1 300 0 300 290 300 50'.split()
        with self.assertRaises(ValueError):alignment(row,{'N1':('x',4,300)})
        with self.assertRaises(ValueError):alignment(row+['AS:i:545'],{'N1':('x',4,80)})
    def test_no_hit_record(self):
        with gzip.open(self.d/'queries.tsv.gz','wt') as f:f.write('Q1\tx\t200\n')
        with gzip.open(self.d/'alignments.paf.gz','wt') as f:f.write('')
        with self.assertRaises(ValueError):list(records(self.d))
    @unittest.skipUnless(shutil.which('minimap2') and shutil.which('diamond'),'Requires both local tools')
    def test_workflow(self):
        rng=random.Random(12)
        codons='GCT CGT AAT GAT TGT CAA GAA GGT CAT ATT CTT AAA ATG TTT CCT TCT ACT TGG TAT GTT'.split()
        code=dict(zip(codons,'ARNDCQEGHILKMFPSTWYV'))
        refs,nt,q=[self.d/x for x in ['refs','nt','q']]
        with refs.open('w') as fa,nt.open('w') as rf,q.open('w') as query:
            for j,(aa_tax,dna_tax) in enumerate([(4,4),(4,3),(3,3)]):
                c=rng.choices(codons,k=120)
                s=''.join(c)
                fa.write(f">ref|XP_{j}.1|{aa_tax} Example OS=Test\n"+''.join(code[x] for x in c)+'\n')
                rf.write(f">ref{j} taxid={dna_tax}\n{s}\n")
                query.write(f'>Q_{j}\n'+(s if j==0 else s.translate(str.maketrans('ACGT','TGCA'))[::-1])+'\n')
            query.write('>nomatch\n'+'N'*300+'\n')
        build(refs,self.d/'db','diamond',1)
        args=SimpleNamespace(nucleotide=nt,minimap2='minimap2',nt_matches=None,fasta=q,db=self.d/'db',
            matches=None,abundance=None,functions=None,threads=1,diamond='diamond',groups=self.groups,nodes=self.nodes,
            merged=None,out=self.d/'both',target='A',mode='both',fasta_sha256=None)
        counts=run(args)
        self.assertEqual(counts['tier'],{'corroborated':2,'unresolved':2})
        self.assertEqual(counts['lineage'],{'A':1,'B':1,'unresolved':2})
        args.matches=args.out/'search'
        args.nt_matches=args.out/'nucleotide'
        for mode,target in [('focal','B'),('exploratory',None)]:
            args.mode,args.target,args.out=mode,target,self.d/mode
            self.assertEqual(run(args)['lineage'],counts['lineage'])
            with gzip.open(args.out/mode/'catalog.tsv.gz','rt') as f:
                r=list(csv.DictReader(f,delimiter='\t'))
                self.assertEqual(r[1]['info:decision'],'between_sources')
                self.assertEqual(r[2]['info:nt_strand'],'-')
                self.assertEqual(r[2]['role'],'target_candidate' if target else 'lineage_candidate')
        nt.write_text(nt.read_text()+'\n')
        with self.assertRaises(ValueError):verified(args.nt_matches,digest(q),digest(nt))
