"""PE integrity checks independent of an installed fastp executable."""
import gzip
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import read_qc as qc


def record(name, seq='AACCGGTT', qual='!!!?HHHH'):
    return f'@{name}\n{seq}\n+\n{qual}\n'


class ReadQC(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.out = self.base/'qc'
        self.out.mkdir()
        self.a = self.base/'left.fq'
        self.b = self.base/'right.fq.gz'
        self.inputs([record('a/1'), record('z/1')], [record('a/2'), record('z/2')])

    def inputs(self, a, b):
        self.a.write_text(''.join(a))
        with gzip.open(self.b, 'wt') as f:
            f.writelines(b)

    def mock_fastp(self, left, right, raw=4, raw_bases=32, final=2, bases=16):
        def tool(argv, **options):
            def flag(k):
                return argv[argv.index('--'+k)+1]
            self.assertEqual(argv[0], 'fastp')
            self.assertIn('--detect_adapter_for_pe', argv)
            self.assertEqual(flag('in1'), str(self.a.resolve()))
            self.assertEqual(flag('in2'), str(self.b.resolve()))
            self.assertTrue(options['check'])
            Path(flag('out1')).write_text(left)
            Path(flag('out2')).write_text(right)
            data = dict(summary=dict(before_filtering=dict(total_reads=raw, total_bases=raw_bases),
                                     after_filtering=dict(total_reads=final, total_bases=bases)),
                        filtering_result={'passed_filter_reads':final})
            Path(flag('json')).write_text(json.dumps(data))
            Path(flag('html')).write_text('<html>test</html>')
        return patch.object(qc.subprocess, 'run', side_effect=tool)

    def run_trim(self, **opts):
        return qc.process('sample_1', self.a, self.b, self.out, 2, min_length=4, **opts)

    def test_clip_only_requested_mate_and_verify_identity(self):
        with self.mock_fastp(record('z/1','CGGTT','?HHHH'), record('z/2'), bases=13) as tool:
            meta = self.run_trim(clip_r1=3)
        args = tool.call_args.args[0]
        self.assertEqual(args[args.index('--trim_front1')+1], '3')
        self.assertEqual(args[args.index('--trim_front2')+1], '0')
        self.assertEqual(json.loads((self.out/'qc.json').read_text()), meta)
        self.assertEqual((meta['raw_pairs'], meta['kept_pairs'], meta['kept_bases']), (2, 1, 13))
        self.assertAlmostEqual(meta['raw'][0]['q30_fraction'], 5/8)
        self.assertAlmostEqual(meta['kept'][0]['gc_fraction'], 3/5)
        read = lambda filename: gzip.decompress((self.out/filename).read_bytes()).decode()
        self.assertEqual(read('R1.fq.gz'), record('sample_1.2/1','CGGTT','?HHHH'))
        self.assertEqual(read('R2.fq.gz'), record('sample_1.2/2'))
        self.assertIn('sample_1.2\t2\tz/1\tz/2\n', read('ids.tsv.gz'))
        self.assertEqual(self.a.read_text(), record('a/1') + record('z/1'))

    def test_headers(self):
        headers = ['fragment', 'id/{}', 'SRR123.1.{}', 'spot {}:N:0:ACGT',
                   'ERR100.1 machine:5:2:3/{}', 'SRR100.1 {} length=8']
        self.inputs(*[[record(h.format(i)) for h in headers] for i in [1,2]])
        self.assertEqual(len(list(qc.pairs(self.a, self.b))),len(headers))

    def test_unmatched_or_truncated_reads(self):
        good = record('a/1')
        for a, b in [(good, ''), (good, record('b/2')), (good, record('a/1')),
                     (good, record('a')), (good, record('a/2 1:N:0:a')),
                     (good, record('a/2', 'AAAAAAXA')), (good, record('a/2',qual='!!!**')),
                     (good, record('a/2',qual=' !!!!!!!')), (good, record('a/2').replace('+','-')),
                     (record('ERR100.1 machine/1'), record('ERR100.1 machine/1')),
                     (good, record('a/2')[:-3])]:
            with self.subTest(a=a,b=b):
                self.inputs([a], [b])
                with self.assertRaises(ValueError):
                    list(qc.pairs(self.a, self.b))

    def test_duplicate_in_empty_and_reused_inputs(self):
        for case in [[], ['z','a','z']]:
            self.inputs(*[[record(name+'/'+i) for name in case] for i in '12'])
            with patch.object(qc.subprocess,'run') as tool:
                with self.assertRaises(ValueError):
                    self.run_trim()
                tool.assert_not_called()
        with self.assertRaises(ValueError):
            qc.process('a', self.a, self.a, self.out, 1)
        (self.out/'test.txt').write_text('preserve')
        with self.assertRaises(ValueError):
            self.run_trim()
        self.assertEqual((self.out/'test.txt').read_text(), 'preserve')

    def test_changed_base_or_quality_never_published(self):
        for raw in [record('a/1',seq='ACCCGGTT'), record('a/1',qual='!!!!IIII'),
                    record('a/1',seq='AAC',qual='!!!')]:
            with tempfile.TemporaryDirectory() as d:
                self.out = Path(d)
                with self.mock_fastp(raw,record('a/2')), self.assertRaises(ValueError):
                    self.run_trim()
                self.assertFalse((self.out/'qc.json').exists())
                self.assertFalse((self.out/'R1.fq.gz').exists())

    def test_duplicate_unknown_or_reordered_trimmed_ids(self):
        for names in [['a','a'], ['z','a'], ['w'], []]:
            a, b = [''.join(record(n+'/'+i) for n in names) for i in '12']
            with tempfile.TemporaryDirectory() as d:
                self.out = Path(d)
                with self.mock_fastp(a,b,final=2*len(names),bases=16*len(names)), self.assertRaises(ValueError):
                    self.run_trim()

    def test_report_must_reconcile(self):
        for opt in [dict(raw=12), dict(final=1), dict(raw_bases=45), dict(bases=12)]:
            with tempfile.TemporaryDirectory() as d:
                self.out = Path(d)
                with self.mock_fastp(record('a/1'), record('a/2'), **opt), self.assertRaises(ValueError):
                    self.run_trim()

    def test_input_guards(self):
        for sample, opts in [('../x',{}), ('a/b',{}), ('a',dict(clip_r1=-1)),
                             ('b',dict(min_length=False)), ('c',dict(clip_r2=.5))]:
            with self.assertRaises(ValueError):
                qc.process(sample,self.a,self.b,self.out,1,**opts)
