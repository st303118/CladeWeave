import sys,unittest,tempfile,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import fine_rank as f, panel_check, report_de, model_review
import lineage_de as de

class Tax:
    def label(self,t):return 'green_plants' if t<90 else 'animals'
    def ancestor(self,t,r):
        return dict(genus=t,family=10 if t<=3 else 20,order=30,**{'class':40},phylum=50)[r]

def example():
    r=dict.fromkeys(de.FIELDS,'')
    r.update(id='a',channel='primary',lineage='green_plants',competitors='1;2;4',dna_identity='0',protein_percent='80')
    e=dict.fromkeys(f.evidence.FIELDS,'')
    e.update(id='a',base_aa='4',new_aa='1;2',base_score='74',new_score='100',aa_length='125',aa_coverage='.9',
        aa_identity='80',aa_evalue='1e-22',protein_call='green_plants')
    return r,e

class Fine(unittest.TestCase):
    def test_family_improves(self):
        r,e=example()
        x,y,why=f.call(r,e,Tax())
        self.assertEqual((x['family'],x['genus'],y,why),('10','',[4],'superseded'))
        self.assertEqual(x['competitors'],r['competitors'])
        self.assertEqual(r['family'],'')
    def test_threshold_strict(self):
        r,e=example()
        for z in [{'base_score':'75'},{'aa_length':'109'},{'aa_coverage':'.749'}]:
            self.assertFalse(f.call(r,dict(e,**z),Tax())[0]['family'])
    def test_never_drop_nt(self):
        r,e=example()
        for k in ('base_nt','new_nt'):
            x,y,_=f.call(r,dict(e,**{k:'4'}),Tax())
            self.assertFalse(x['family'])
            self.assertEqual(y,[])
    def test_no_new_rank_for_recovery(self):
        r,e=example()
        for c in ['unresolved','coding','recovery_only']:
            r.update(channel=c,lineage='unresolved',recovery_only='green_plants' if c=='recovery_only' else '')
            self.assertEqual(f.call(r,e,Tax())[0],r)
            with self.assertRaises(ValueError):f.call(dict(r,order='30'),e,Tax())
    def test_conflict_before_supersession(self):
        r,e=example()
        with self.assertRaises(ValueError):f.call(dict(r,competitors='1;2;99'),dict(e,base_aa='99'),Tax())
    def test_incomplete(self):
        r,e=example()
        for changed in [dict(e,id='b'),dict(e,new_aa='1'),dict(e,aa_identity='85'),dict(e,new_score='nan')]:
            with self.assertRaises(ValueError):f.call(r,changed,Tax())
    def test_protein_alone_not_genus(self):
        r,e=example()
        r.update(competitors='1',protein_percent='100')
        e.update(base_aa='1',new_aa='1',aa_identity='100')
        self.assertFalse(f.call(r,e,Tax())[0]['genus'])
        r.update(dna_identity='.94')
        e.update(new_nt='1',new_nt_length='230',new_nt_coverage='.8')
        self.assertEqual(f.call(r,e,Tax())[0]['genus'],'1')
    def test_parent_withheld(self):
        class Conflict(Tax):
            def ancestor(self,t,r):return t if r=='order' else super().ancestor(t,r)
        r,e=example()
        x=f.call(r,e,Conflict())[0]
        self.assertEqual(x['family_reason'],'parent_withheld')
    def test_nested_both_molecules(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            for k in ('faa','fna'):
                (p/('base.'+k)).write_text('>a\nAAA\n')
                (p/('new.'+k)).write_text('>b\nCCC\n>a\nAAA\n')
            (p/'q.fa').write_text('>q\nGGG\n')
            panel_check.compare(p/'base',p/'new',p/'out',[p/'q.fa'])
            self.assertEqual(de.load(p/'out/nested.json')['exact_dna'],['q'])
            (p/'new.fna').write_text('>a\nAAG\n>b\nCCC\n')
            with self.assertRaises(ValueError):panel_check.compare(p/'base',p/'new',p/'bad')
    def test_changed_options(self):
        x=dict(version='v',code={},min_aligned_aa=30,min_query_coverage=.55,
          search=dict(version=1,engine_sha256='a',command=['x'],fields=[],kind='k'),
          nt_search=dict(version=2,engine='s',options=[],schema='n',threads=1))
        self.assertNotEqual(f.search_key(x),f.search_key(dict(x,search=dict(x['search'],command=['y']))))
    def test_nan_not_probability(self):
        with self.assertRaises(ValueError):de.adjust([dict(p='nan',lfc='0')])
        self.assertFalse(model_review.close('NA',0.))
    def test_chosen_test_and_integrity(self):
        with tempfile.TemporaryDirectory() as td:
            w=Path(td)
            (w/'fit').mkdir()
            (w/'labels.tsv').write_text('id\tchannel\tgroup\na\tprimary\t30\nb\trecovery_only\t\n')
            (w/'fit/groups.tsv').write_text('group\tselected\teligible\tfitted\treason\n30\t1\t1\t1\tok\n')
            (w/'de.tsv').write_text('id\trank\ttaxid\tbaseline\tcontrast\tmethod\tlog2FoldChange\tp\twithin_group_bh\treport_bh\tsignificant\na\torder\t30\tA\tB\tWald\t1\t.02\t.02\t.02\t1\na\torder\t30\tA\tB\tQL\t1\t.07\t.07\t.07\t0\n')
            de.save(w/'run.json',dict(mode='focal',rank='order',baseline='A',adjustment='focal',outputs={str(p.relative_to(w)):de.digest(p) for p in w.rglob('*.tsv')}))
            for primary,calls in [('QL','0'),('Wald','1')]:
                report_de.summarize(w,w/primary,primary)
                self.assertEqual(next(de.table(w/primary/'summary.tsv'))['calls'],calls)
            (w/'labels.tsv').write_text('')
            with self.assertRaises(ValueError):report_de.summarize(w,w/'invalid')
