import argparse
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import cladeweave_cli as cli


class EntryPoints(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)

    def options(self,*extra):
        return cli.parser().parse_args(['run','--refs','refs','--out',str(self.folder/'out'),*extra])

    def test_routes(self):
        self.assertTrue(cli.validate(self.options('--samples','design.csv','--strand','RF')))
        self.assertTrue(cli.validate(self.options('--samples','d','--strand','U','--fasta','f')))
        self.assertFalse(cli.validate(self.options('--fasta','f')))
        self.assertFalse(cli.validate(self.options('--fasta','f','--samples','d','--quant','q')))
        for bad in ([],['--samples','d'],['--fasta','f','--strand','RF'],['--quant','q'],
                    ['--fasta','f','--memory','4'],['--fasta','f','--threads','0'],
                    ['--fasta','f','--workers','3'],['--fasta','f','--clip-r2','3']):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                cli.validate(self.options(*bad))

    def test_csv_in_another_directory(self):
        data = self.folder/'project'
        (data/'reads').mkdir(parents=True)
        path = data/'samples.csv'
        path.write_bytes((cli.ROOT/'examples/reads.csv').read_bytes().replace(b'\n',b'\r\n'))
        with path.open() as handle:
            for row in csv.DictReader(handle):
                for k in ('R1','R2'):
                    (data/row[k]).write_text(row[k])
        canonical = cli.sheet(path,self.folder)
        self.assertEqual(cli.ra.manifest(canonical)[0]['R1'], (data/'reads/C1_R1.fastq.gz').resolve())

    def test_quant_template(self):
        canonical = cli.sheet(cli.ROOT/'examples/conditions.csv',self.folder,False)
        self.assertEqual(list(cli.ra.design(cli.ra.read_samples(canonical))),['control','treated'])

    def test_bad_sheet_stops_before_analysis(self):
        f = self.folder/'wrong.csv'
        f.write_text('sample,condition\nA,"treated"\n')
        with self.assertRaises(ValueError):
            cli.sheet(f,self.folder,False)

    def test_different_reference_rejected_before_search(self):
        f = self.folder/'tx.fa'
        f.write_text('>a\nACGT\n>b\nACGT\n')
        design = cli.ROOT/'examples/conditions.csv'
        for i,name in enumerate(('C1','C2','C3','T1','T2','T3')):
            d = self.folder/name
            d.mkdir()
            (d/'quant.sf').write_text('Name\tLength\tEffectiveLength\tTPM\tNumReads\n'
                f'a\t5\t3\t1\t{i+2}\nb\t4\t3\t1\t{i+1}\n')
        a = self.options('--fasta',str(f),'--samples',str(design),'--quant',str(self.folder))
        with patch.object(cli,'check_references'), self.assertRaisesRegex(ValueError,'IDs or lengths'):
            cli.execute(a)
        self.assertFalse((a.out/'run.json').exists())
