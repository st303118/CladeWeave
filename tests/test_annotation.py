"""Regression checks for evidence handling. The integration run uses a real DIAMOND binary."""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import csv
import gzip
import json
import os
import random
import shutil
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from annotate import classify, Hit, Ref, parse, run, read_xrefs
from taxonomy import Taxonomy
from search import build, parse_header, search, check, SEARCH_OUTPUTS

DIAMOND=os.environ.get('DIAMOND') or shutil.which('diamond')


def match(taxid, score=100, span=300, title='Test protein', accession='ABC'):
    return Hit(Ref(accession,taxid,title,'Example','g','sp'),
               score,1e-25,90,span//3,1,span,300,1,0.9)


class Annotation(unittest.TestCase):
    def setUp(self):
        tmp=TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d=Path(tmp.name)
        self.nodes=self.d/'nodes.dmp'
        self.nodes.write_text('1 | 1 | no rank |\n2 | 1 | group |\n3 | 1 | group |\n'
                              '4 | 2 | species |\n5 | 2 | species |\n')
        self.merged=self.d/'merged.dmp'
        self.merged.write_text('10 | 4 |\n')
        self.labels=self.d/'groups.tsv'
        self.labels.write_text('taxid\tlabel\n2\tgroup_A\n3\tgroup_B\n')
        self.tree=Taxonomy(self.nodes,self.merged,self.labels)

    def test_taxonomy(self):
        self.assertEqual(self.tree.path(10),(4,2,1))
        self.assertEqual(self.tree.lca([10,5]),2)
        self.assertEqual(self.tree.lca([4,3]),1)
        self.assertIsNone(self.tree.lca([4,9999]))
        self.assertIsNone(self.tree.label(66))

    def test_bad_groups(self):
        for rows in ['2\ta\n4\tb','2\ta\n3\ta','9\tx\n3\ty','2\ta\n3\tno_hit']:
            self.labels.write_text('taxid\tlabel\n'+rows+'\n')
            with self.assertRaises(ValueError):Taxonomy(self.nodes,self.merged,self.labels)

    def test_malformed_tree(self):
        self.nodes.write_text('1|1|root|\n2|3|id|\n3|2|id|\n')
        with self.assertRaises(ValueError):Taxonomy(self.nodes,None,self.labels)

    def test_unknown_and_conflict_veto(self):
        self.assertEqual(classify([],self.tree,{})[0],'no_hit')
        self.assertEqual(classify([match(4),match(3,91)],self.tree,{})[0],'mixed')
        self.assertEqual(classify([match(4),match(99,91)],self.tree,{})[0],'unresolved')
        self.assertEqual(classify([match(2,91),match(4)],self.tree,{})[0],'group_A')

    def test_coverage_and_ties(self):
        self.assertEqual(classify([match(4,span=147)],self.tree,{})[0],'unresolved')
        self.assertEqual(classify([match(4,span=150)],self.tree,{})[0],'group_A')
        a,b=match(4,title='Enzyme',accession='AAA'),match(5,title='Other',accession='BBB')
        x=classify([a,b], self.tree,{})
        self.assertEqual(x,classify([b,a],self.tree,{}))
        self.assertEqual(x[1]['annotation_state'],'competing_titles')
        self.assertEqual(x[1]['lca_taxid'],2)
        self.assertEqual(x[1]['support'],'multiple_taxids')

    def test_xref_and_compartment(self):
        x=classify([match(4,title='chloroplast translocator')],self.tree,{'ABC':['GO:12','','','','']})
        self.assertEqual(x[1]['ref_GO'],'GO:12')
        self.assertEqual(x[1]['compartment_keyword'],1)
        self.assertEqual(x[0],'group_A')
        broken=self.d/'bad.tsv'
        broken.write_text('Entry\tGO\n')
        with self.assertRaises(ValueError):read_xrefs(broken)

    def test_header(self):
        self.assertEqual(parse_header('sp|U1|EX Test protein OS=Example organism OX=3 GN=gene PE=1 SV=1'),
                         ('U1',3,'Test protein','Example organism','gene','sp'))
        with self.assertRaises(ValueError):parse_header('test protein without taxonomy')

    def test_reverse_coordinates_and_bad_scores(self):
        row='Q1 P1 106 1e-13 50 70 210 1 300 1 70 80 -1'.split()
        self.assertEqual(parse(row,[None,match(4).ref],300).coverage,0.7)
        for i,v in [(2,'inf'),(1,'P0'),(3,'0.1'),(6,'301'),(8,'301'),(12,'1')]:
            invalid=row.copy()
            invalid[i]=v
            with self.assertRaises(ValueError):parse(invalid,[None,match(4).ref],300)

    @unittest.skipUnless(DIAMOND,'Set DIAMOND to run translated-search integration')
    def test_fasta_to_both_modes(self):
        codons='GCT CGT AAT GAT TGT CAA GAA GGT CAT ATT CTT AAA ATG TTT CCT TCT ACT TGG TAT GTT'.split()
        table=dict(zip(codons,'ARNDCQEGHILKMFPSTWYV'))
        rng=random.Random(735)
        refs=self.d/'ref.faa'
        query=self.d/'query.fa'
        with refs.open('w') as fa,query.open('w') as q:
            for i,taxid in enumerate((4,3),1):
                dna=rng.choices(codons,k=140)
                prot=''.join(table[x] for x in dna)
                fa.write(f'>sp|A{i}|EX Example{i} OS=Example sp. OX={taxid} PE=1 SV=1\n{prot}\n')
                s=''.join(dna)
                if i==2:s=s.translate(str.maketrans('ACGT','TGCA'))[::-1]
                q.write(f'>name:{i} text\n{s}\n')
            q.write('>empty_match\n'+'N'*240+'\n')
        db=self.d/'index'
        build(refs,db,DIAMOND,1)
        args=SimpleNamespace(mode='both',target='group_A',fasta=query,db=db,
             nodes=self.nodes,merged=self.merged,groups=self.labels,functions=None,abundance=None,
             out=self.d/'out',threads=1,diamond=DIAMOND,fasta_sha256=None,matches=None)
        result=run(args)
        self.assertEqual(dict(result['lineage']),dict(group_A=1,group_B=1,unresolved=1))
        with gzip.open(args.out/'evidence.tsv.gz','rt') as f:
            rows=list(csv.DictReader(f,delimiter='\t'))
        self.assertEqual(rows[1]['info:frame'],'-1')
        self.assertEqual(rows[2]['info:reason'],'no_match')
        matches=args.out/'search'
        check(matches,'search-v1',SEARCH_OUTPUTS)
        args.matches=matches
        args.out=self.d/'bad'
        query.write_text(query.read_text().replace('name:1','renamed'))
        with self.assertRaises(ValueError):run(args)
        self.assertFalse(args.out.exists())
        (matches/'matches.tsv.gz').write_bytes(b'changed')
        with self.assertRaises(ValueError):check(matches,'search-v1',SEARCH_OUTPUTS)
