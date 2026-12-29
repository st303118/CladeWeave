"""Paired-read workflow checks independent of a cluster or large references."""
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import raw_workflow as wf
import raw_assembly as ra
import raw_quant as rq
import strand_check as orient


class Run(unittest.TestCase):
    def setUp(self):
        self.work = tempfile.TemporaryDirectory()
        self.addCleanup(self.work.cleanup)
        self.root = Path(self.work.name)
        self.sheet = self.root/'samples.tsv'
        self.lines = ['sample\tcondition\tunit\tR1\tR2']
        for k in range(6):
            g = 'control' if k < 3 else 'shift'
            self.lines.append(f's{k}\t{g}\tu{k}\ta{k}\tb{k}')
            for mate in 'ab':
                (self.root/(mate+str(k))).write_text(mate+str(k))
        self.write()

    def write(self):
        self.sheet.write_text('\n'.join(self.lines)+'\n')

    def test_mates_and_groups(self):
        self.assertEqual(ra.design(ra.manifest(self.sheet)),{'control':3,'shift':3})
        with self.assertRaises(ValueError):
            ra.design(ra.manifest(self.sheet)[1:])
        for old,new in [('s1','S0'),('u1','U0'),('a1','b3'),('b1','a1'),('s1','matrix/name'),
                        ('s1','index'),('s1','matrices'),('s1','s0.log'),('s0','S1.log'),('s0','quantification.json')]:
            with self.subTest(old=old,new=new):
                self.write()
                self.sheet.write_text(self.sheet.read_text().replace(old,new))
                with self.assertRaises(ValueError):
                    ra.manifest(self.sheet)

    def test_sheet_edit_during_hashing(self):
        h = ra.hashes
        def change(rows):
            self.sheet.write_text(self.sheet.read_text().replace('control','mock'))
            return h(rows)
        with patch.object(ra,'hashes',side_effect=change),patch.object(ra,'versions',return_value={}):
            with self.assertRaisesRegex(ValueError,'changed during preflight'):
                ra.assemble(self.sheet,self.root/'new','RF',1,1)
        self.assertFalse((self.root/'new').exists())

    def test_orientation(self):
        self.assertEqual(ra.TYPES,{'U':'IU','FR':'ISF','RF':'ISR'})
        for forward,reverse,x in [(1,97,'insufficient'),(90,10,'FR'),(10,90,'RF'),(62,38,'U'),(67,33,'ambiguous')]:
            self.assertEqual(orient.verdict(forward,reverse),x)
        rows = ra.manifest(self.sheet)
        pairs = ra.hashes(rows)
        record = {'reference':'a'*64,'data':[dict(sample=s,FR=1,RF=199,sampled=201,direction='RF',
                       r1_sha256=q['R1'],r2_sha256=q['R2']) for s,q in pairs.items()]}
        path = self.root/'evidence.json'
        path.write_text(json.dumps(record))
        self.assertEqual(ra.direction(rows,pairs,'RF',path)['basis'],'CDS')
        with self.assertRaises(ValueError):
            ra.direction(rows,pairs,'FR',path)
        record['data'][3]['r2_sha256']='f'*64
        path.write_text(json.dumps(record))
        with self.assertRaises(ValueError):
            ra.direction(rows,pairs,'RF',path)

    def test_label_rank(self):
        with patch.object(wf.de,'Tree') as tree:
            tree.return_value.ancestor.return_value=55
            tree.return_value.label.return_value='green_plants'
            self.assertEqual(wf.plan('both','class','green_plants',55,self.root),('focal','exploratory'))
            for mode,target,t in [('both','other',55),('exploratory',None,55),('focal','green_plants',56),('both',None,None)]:
                with self.assertRaises(ValueError):
                    wf.plan(mode,'class',target,t,self.root)
            self.assertEqual(wf.plan('exploratory','class',None,None,self.root),('exploratory',))

    def test_fragment_accounting(self):
        d = self.root
        (d/'aux_info').mkdir()
        meta = d/'aux_info/meta_info.json'
        m = dict(num_processed=140,num_mapped=70,library_types=['ISR'],num_valid_targets=2,num_decoy_targets=0,percent_mapped=50.)
        meta.write_text(json.dumps(m))
        (d/'lib_format_counts.json').write_text(json.dumps(dict(expected_format='ISR',compatible_fragment_ratio=.98)))
        header = 'Name\tLength\tEffectiveLength\tTPM\tNumReads\n'
        data = 'q1\t900\t660\t750000\t52.5\nq2\t900\t660\t250000\t17.5\n'
        def verify(text):
            (d/'quant.sf').write_text(header+text)
            return rq.verify_library(d,{'q1':900,'q2':900},140,'ISR')
        self.assertEqual(verify(data)['mapped_pairs'],70)
        for old,new in [('17.5','1.5'),('17.5','NaN'),('q1','q2'),('q1','q3'),('900','870'),('660','0')]:
            with self.assertRaises(ValueError):
                verify(data.replace(old,new))
        for change in [dict(num_processed=280),dict(library_types=['IU']),dict(num_targets=3),dict(num_valid_targets=3),dict(num_decoy_targets=1),dict(percent_mapped=35)]:
            meta.write_text(json.dumps(dict(m,**change)))
            with self.assertRaises(ValueError):
                verify(data)

    def test_channel_summary(self):
        d = self.root
        (d/'samples.tsv').write_text('sample\tcondition\ns1\twarm\n')
        (d/'NumReads.tsv').write_text('id\ts1\na\t10\nb\t2.5\nc\t1.5\n')
        tab = d/'assignments.tsv'
        tab.write_text('id\tchannel\tlineage\tclass\na\tprimary\tgreen_plants\t88\nb\tcoding\tunresolved\t\nc\trecovery_only\tunresolved\t\n')
        wf.representation(d,d,d,'class',d)
        rows = list(wf.de.table(d/'representation.tsv'))
        self.assertEqual(sum(float(r['estimated_fragments']) for r in rows if r['taxid']),10)
        self.assertEqual(sum(float(r['estimated_fragments']) for r in rows),14)
        tab.write_text(tab.read_text().rstrip()+'\t88\n')
        with self.assertRaises(ValueError):
            wf.representation(d,d,d,'class',d)

    def test_identical_fit_different_adjustment(self):
        header='id\tbaseline\tcontrast\ttaxid\tmethod\tlog2FoldChange\tp\twithin_group_bh\treport_bh\n'
        r='a\tA\tB\t9\tQL\t1.2\t0.01\t0.03\t'
        (self.root/'joint').mkdir()
        (self.root/'de.tsv').write_text(header+r+'0.03\n')
        p=self.root/'joint/de.tsv'
        p.write_text(header+r+'0.06\n')
        self.assertEqual(wf.compare_tests(self.root,p.parent,9),1)
        p.write_text(p.read_text().replace('0.01','0.02'))
        with self.assertRaises(ValueError):
            wf.compare_tests(self.root,p.parent,9)

    def test_cli(self):
        args = wf.parser().parse_args('run --sheet reads --strand U --memory 12 --mode exploratory --out trial --panels refs --taxonomy tree'.split())
        with patch.object(ra,'versions'),patch.object(ra,'assemble') as assemble,patch.object(rq,'quantify') as quant,patch.object(ra,'run') as search,patch.object(wf,'analyze') as de:
            args.panels=self.root
            args.taxonomy=self.root
            args.out=self.root/'new'
            for f in ('base.faa','base.fna','broad.faa','broad.fna'):
                (self.root/f).touch()
            wf.run(args)
            self.assertTrue(assemble.call_args.kwargs['normalize'])
            self.assertEqual(quant.call_count,1)
            self.assertNotIn('--target',search.call_args.args[0])
            self.assertEqual(de.call_args.kwargs['mode'],'exploratory')
