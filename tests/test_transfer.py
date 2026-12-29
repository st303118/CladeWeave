import csv
import gzip
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

SRC=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(SRC))
from search import parse_header
from transfer import decide, check_pair, paired
sys.path.insert(0,str(SRC/'community/transfer'))
from verify import scan
from score_transfer import metrics, gate
from prepare import sources


def hit(label='A',**details):
    raw=dict(tier='supported',decision='protein_only',candidate=label,protein_call=label,
             near_groups=label,reason='consistent_group',compartment_keyword='0',nt_call='no_hit',
             nt_state='no_alignment',nt_group_window='',pident='83',aligned_aa='125',
             query_coverage='0.86',protein_coverage='0.80',evalue='1e-42')
    raw.update(details)
    return {'call:combined':label if raw['tier']=='supported' else 'unresolved',
            **{'info:'+k:str(v) for k,v in raw.items()}}


def blank(**details):
    raw=dict(tier='unresolved',decision='insufficient_evidence',protein_call='no_hit',near_groups='',
             reason='no_match',compartment_keyword='',pident='',aligned_aa='',query_coverage='',
             protein_coverage='',evalue='')
    return hit('',**{**raw,**details})


class Tests(unittest.TestCase):
    def test_genbank(self):
        self.assertEqual(parse_header('gb|AAA12345.1|45 product OS=Species A'),('AAA12345.1',45,'product','Species A','','gb'))
        for text in ('gb|ABC12.2|4 x OS=A','gb|AAA12345|4 x OS=A','gb|AAA12345.1|0 x OS=A'):
            with self.assertRaises(ValueError):parse_header(text)

    def test_fixed_species_split(self):
        plan=json.loads((SRC/'community/transfer/protocol.json').read_text())
        d,c=set(plan['development']),set(plan['confirmation'])
        self.assertEqual((len(d),len(c),d&c),(5,11,set()))
        self.assertEqual(d|c,{int(r['taxid']) for r in sources() if r['use']=='test'})

    def test_every_grid_offset(self):
        word='TGA'*20
        matches=scan({word})
        self.assertFalse(matches(word[:-1]))
        for i in range(60):self.assertTrue(matches('C'*i+word+'A'*3))

    def test_upper_and_recovery_channels(self):
        self.assertEqual(decide(hit(),hit())[:2],('A','original'))
        self.assertEqual(decide(blank(),hit()),('A','recovered','expanded_alignment'))
        weak=hit(tier='tentative',decision='limited_single_source',pident=39)
        self.assertEqual(decide(weak,hit()),('A','recovered','extended_alignment'))
        self.assertEqual(decide(weak,weak)[1],'recovered')
        self.assertEqual(decide(blank(),weak)[1],'abstain')

    def test_competitors(self):
        for old in (hit('B'),blank(reason='outside_group_map'),blank(nt_group_window='B'),
                    blank(near_groups='B;A'),blank(decision='competing_hits'),
                    blank(decision='disjoint_segments'),blank(reason='short_tied_hit'),
                    blank(nt_call='mixed'),blank(compartment_keyword=1)):
            self.assertEqual(decide(old,hit())[1],'abstain')
        self.assertEqual(decide(hit(),blank())[1],'abstain')
        self.assertEqual(decide(blank(),hit(compartment_keyword=1))[1],'abstain')

    def test_short_gate(self):
        short=hit(aligned_aa=58,decision='limited_single_source',tier='tentative',protein_coverage=.14)
        self.assertEqual(decide(blank(),short)[1],'recovered')
        short['info:pident']='57'
        self.assertEqual(decide(blank(),short)[1],'abstain')

    def test_identifiers(self):
        with TemporaryDirectory() as d:
            root=Path(d)
            for sub,seq in [('base','A'),('broad','B')]:
                (root/sub).mkdir()
                with gzip.open(root/sub/'evidence.tsv.gz','wt') as f:
                    f.write('transcript_id\tlength_nt\tcall:combined\n'+seq+'\t200\tunresolved\n')
            with self.assertRaises(ValueError):list(paired(root/'base',root/'broad'))

    def test_mismatched_panel_input(self):
        def record(arm):
            return dict(mode='both',target='A',input_sha256=dict(fasta='f',nucleotide=arm,groups='g'),
                        nt_search=dict(reference=arm),db=dict(source_sha256=arm),group_definitions='group',
                        search=dict(fasta_sha256='f',reference_sha256=arm))
        x,y=record('old'),record('new')
        check_pair(x,y)
        with self.assertRaises(ValueError):check_pair(x,x)
        y['input_sha256']['groups']='another'
        with self.assertRaises(ValueError):check_pair(x,y)

    def test_precision_denominator(self):
        pairs={('A','A'):3,('B','A'):1,('A','unresolved'):2,('A','B'):1,('B','B'):2}
        self.assertEqual(metrics(pairs,'A'),[6,3,1,2,4,1,50,75])
        self.assertEqual(metrics(pairs)[:6],[9,5,2,2,7,2])

    def test_precision_can_veto_gain(self):
        t={}
        for sample in ['coding','short']:
            for g in ['A','ALL']:
                t[sample,'previous',g]=[12,5,0,7,5,0]
                t[sample,'paired',g]=[12,9,1,2,10,1]
        self.assertFalse(gate(t,'A')['coding_ALL_precision'])
        self.assertTrue(gate(t,'A')['short_recall'])


class PairedRun(unittest.TestCase):
    @unittest.skipUnless(__import__('shutil').which('diamond') and __import__('shutil').which('minimap2'),'Needs local aligners')
    def test_standalone_views(self):
        import random
        from types import SimpleNamespace
        import annotate
        import transfer
        from search import build
        rng=random.Random(5581)
        codons='GCT CGT AAT GAT TGT CAA GAA GGT CAT ATT CTT AAA ATG TTT CCT TCT ACT TGG TAT GTT'.split()
        lookup=dict(zip(codons,'ARNDCQEGHILKMFPSTWYV'))
        loci=[[rng.choice(codons) for _ in range(140)] for i in range(3)]
        with TemporaryDirectory() as tmp:
            d=Path(tmp)
            (d/'nodes').write_text('1|1|root|\n2|1|kingdom|\n3|1|kingdom|\n')
            (d/'groups').write_text('taxid\tlabel\n2\tA\n3\tB\n')
            (d/'queries').write_text(''.join('>Q'+str(j)+'\n'+''.join(s)+'\n' for j,s in enumerate(loci)))
            for arm,n in [('base',2),('broad',3)]:
                with (d/(arm+'.faa')).open('w') as p,(d/(arm+'.fna')).open('w') as t:
                    for j in range(n):
                        tid=2+j%2
                        p.write(f'>gb|ABZ0000{j}.1|{tid} Example OS=test\n'+''.join(lookup[c] for c in loci[j])+'\n')
                        t.write(f'>N{j} taxid={tid}\n'+''.join(loci[j])+'\n')
                build(d/(arm+'.faa'),d/(arm+'_index'),'diamond',1)
                args=SimpleNamespace(fasta=d/'queries',db=d/(arm+'_index'),fasta_sha256=None,
                    nucleotide=d/(arm+'.fna'),nodes=d/'nodes',groups=d/'groups',matches=None,
                    nt_matches=None,merged=None,threads=1,functions=None,abundance=None,minimap2='minimap2',diamond='diamond')
                for mode,target in [('focal','A'),('exploratory',None),('both','B')]:
                    args.mode,args.target,args.out=mode,target,d/(arm+mode)
                    annotate.run(args)
                    if not args.matches:args.matches,args.nt_matches=args.out/'search',args.out/'nucleotide'
            views=[]
            for mode in ['both','focal','exploratory']:
                transfer.run(d/('base'+mode),d/('broad'+mode),d/mode)
                with gzip.open(d/mode/'decisions.tsv.gz','rt') as f:
                    views.append(list(csv.DictReader(f,delimiter='\t')))
                import review_channels
                review_channels.export(d/('base'+mode),d/('broad'+mode),d/mode,d/('review'+mode))
                with gzip.open(d/('review'+mode)/'recovery_only.tsv.gz','rt') as f:
                    self.assertEqual(list(csv.DictReader(f,delimiter='\t')),[])
            self.assertEqual(views[0],views[1])
            self.assertEqual(views[0],views[2])
            self.assertEqual([r['channel'] for r in views[0]],['original','original','recovered'])
            (d/'baseboth'/'target_matches.tsv').write_text('altered')
            with self.assertRaises(ValueError):transfer.run(d/'baseboth',d/'broadboth',d/'reject')

class Export(unittest.TestCase):
    def test_no_double_count(self):
        from review_channels import channel
        self.assertEqual(channel('A','A','recovered'),('primary','A'))
        self.assertEqual(channel('A','unresolved','abstain'),('primary','A'))
        self.assertEqual(channel('unresolved','A','recovered'),('recovery_only','A'))
        self.assertEqual(channel('unresolved','A','original'),('unresolved','unresolved'))
        with self.assertRaises(ValueError):channel('unresolved','unresolved','recovered')

    def test_agreement_below_old_reporting_threshold(self):
        old=hit(tier='tentative',decision='limited_single_source',pident=30)
        supported=hit(tier='tentative',decision='limited_single_source',pident=37)
        self.assertEqual(decide(old,supported),('A','recovered','consistent_candidate'))
        self.assertEqual(decide(old,old)[1],'abstain')
        self.assertEqual(decide(old,hit('B'))[1],'abstain')
