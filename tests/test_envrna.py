from pathlib import Path
import csv
import gzip
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import envrna


class Preassembled(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.fa = ROOT/'examples/assembly.fa'
        self.ev = ROOT/'examples/calls.tsv'
        self.hits = ROOT/'examples/hits.tsv'
        self.out = self.tmp/'output'

    def test_both_modes(self):
        a = envrna.run(self.fa, self.out, 'focal', self.ev, 'red_algae',
                       envrna.digest(self.fa), self.hits)
        other = self.tmp/'no_target'
        b = envrna.run(self.fa, other, 'exploratory', self.ev)
        self.assertEqual(a['profile']['lineages'], b['profile']['lineages'])
        self.assertEqual(a['profile']['any_match_rows'], 3)
        self.assertEqual(a['profile']['overlap_rows'], 1)
        self.assertEqual(a['profile']['basis'],dict(agreement=1, single_source=1,
                        conflict=1, ambiguous=1, no_call=1, no_hit=1))
        self.assertFalse((other/'target_evidence.tsv.gz').exists())
        self.assertEqual(a['profile']['assigned_fragments'], {'S1':10, 'S2':10})
        with (self.out/'samples.tsv').open() as h:
            rows = list(csv.DictReader(h, delimiter='\t'))
        self.assertEqual([float(r['percent_assigned']) for r in rows
                         if r['lineage']=='red_algae'], [70,20])
        self.assertEqual(a['assembly']['n50'],5)
        self.assertEqual(a['assembly']['ambiguous_bases'],1)

    def test_catalog_and_compressed_input(self):
        f = self.tmp/'a.fa.gz'
        with gzip.open(f,'wt') as h: h.write('>id one\nacgu\nry\n>id2\nnn\n')
        a = envrna.run(f,self.out,'catalog')
        self.assertEqual(a['assembly']['bases'],8)
        self.assertEqual(a['profile']['lineages'],{'unassessed':2})
        self.assertFalse((self.out/'samples.tsv').exists())

    def test_bad_fasta(self):
        f = self.tmp/'bad.fa'
        for txt in ('', '>id\n', 'AG\n', '>id\nAX\n', '>id\n>two\nA\n',
                    '>same 1\nA\n>same 2\nG\n', '>\nAC\n'):
            f.write_text(txt)
            with self.assertRaises(ValueError): envrna.run(f,self.out,'catalog')
            self.assertFalse(self.out.exists())

    def test_invalid_evidence(self):
        ev = self.tmp/'bad.tsv'
        txt = self.ev.read_text()
        for bad in (txt.replace('tx1','tx2'), txt.replace('tx1','absent'),
                    txt.replace('tx1\t8','tx1\t7'), txt.replace('0.5','NaN'),
                    txt.replace('0.5','-1'), txt.replace('0.5','inf'),
                    txt.replace('source_B','source_A'),txt.replace('red_algae',''),
                    txt.rsplit('tx6',1)[0], txt.replace('tx2\t6','tx2')):
            ev.write_text(bad)
            with self.assertRaises(ValueError): envrna.run(self.fa,self.out,'exploratory',ev)
            self.assertFalse(self.out.exists())

    def test_invalid_hits(self):
        h = self.tmp/'bad.tsv'
        for bad in ('tx1\t8\tred_algae\tdup', 'tx4\t8\tred_algae\tA','tx5\t4\tfungi\tB'):
            h.write_text(self.hits.read_text()+bad+'\n')
            with self.assertRaises(ValueError):
                envrna.run(self.fa,self.out,'focal',self.ev,'red_algae',target_hits=h)
            self.assertFalse(self.out.exists())

    def test_missing_or_incompatible_options(self):
        for mode,ev,target in [('exploratory',None,None),('focal',self.ev,None),
                    ('exploratory',self.ev,'red_algae'),('focal',self.ev,'unresolved'),
                    ('catalog',self.ev,None)]:
            with self.assertRaises(ValueError):envrna.run(self.fa,self.out,mode,ev,target)
        with self.assertRaises(ValueError):
            envrna.run(self.fa,self.out,'exploratory',self.ev,target_hits=self.hits)
        with self.assertRaises(ValueError):
            envrna.run(self.fa,self.out,'catalog',expected='bad-hash')

    def test_preserve_existing_outputs_and_warn_on_absent_target(self):
        r=envrna.run(self.fa,self.out,'focal',self.ev,'unknown_target')
        self.assertFalse(r['profile']['target_seen_in_input'])
        old=(self.out/'manifest.json').read_bytes()
        with self.assertRaises(ValueError):envrna.run(self.fa,self.out,'catalog')
        self.assertEqual(old,(self.out/'manifest.json').read_bytes())

    def test_escape_report(self):
        f = self.tmp/'labels.tsv'
        f.write_text(self.ev.read_text().replace('red_algae','<script>'))
        envrna.run(self.fa,self.out,'focal',f,'<script>')
        report=(self.out/'report.html').read_text()
        self.assertNotIn('<script>',report)
        self.assertIn('&lt;script&gt;',report)


if __name__=='__main__':
    unittest.main()
