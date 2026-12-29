"""Distinguish numerical differences from changes in the reported results."""
import csv
from io import StringIO
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_release import FROZEN, ROOT, prepare_archive
from community.raw.compare_platform import check_summary, compare
sys.path.pop(0)


class PlatformRefits(unittest.TestCase):
    header = 'id\tmethod\tcontrast\tlog2FoldChange\tp\tsignificant\n'
    row = 'a\tQL\tB\t1.2\t0.01\t1\n'

    def check_rows(self, rows):
        with tempfile.TemporaryDirectory() as tmp:
            old = Path(tmp) / 'old.tsv'
            new = Path(tmp) / 'new.tsv'
            old.write_text(self.header + self.row)
            new.write_text(self.header + rows)
            stream = StringIO()
            count, diff = compare(old, new, csv.writer(stream, delimiter='\t'))
            self.assertEqual(count, 1)
            self.assertEqual(len(stream.getvalue().splitlines()), sum(diff.values()))
            return diff

    def test_report_numerical_drift(self):
        self.assertFalse(self.check_rows(self.row.replace('0.01', '0.010000001')))
        self.assertEqual(self.check_rows(self.row.replace('0.01', '0.0100001')), {('QL', 'p'): 1})

    def test_reject_changed_decisions_and_invalid_values(self):
        for row in [self.row + self.row, self.row.replace('a', 'b'), self.row.replace('1.2', '-1.2'),
                    self.row.replace('0.01', 'NA'), self.row.replace('0.01', 'NaN'),
                    self.row.replace('0.01', '1.1'), self.row.replace('\t1\n', '\t0\n')]:
            with self.subTest(row=row), self.assertRaises(ValueError):
                self.check_rows(row)

    def test_original_summary_and_recounted_model_denominators(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            old, new, results = (directory/f for f in ('old.tsv', 'new.tsv', 'de.tsv'))
            fields = 'taxid\tcontrast\teligible\tprimary\ttested\tcalls\tsensitivity\tsensitivity_calls'
            row = '7\tshift\t2\tQL\t2\t1\tWald\t0'
            old.write_text(fields+'\n'+row+'\n')
            results.write_text('id\ttaxid\tcontrast\tmethod\tp\n'
                               'a\t7\tshift\tQL\t0.01\nb\t7\tshift\tQL\t0.6\n'
                               'a\t7\tshift\tWald\t0.1\nb\t7\tshift\tWald\tNA\n')
            header = fields+'\tprimary_tested\tsensitivity_tested\n'
            valid = row+'\t2\t1\n'
            new.write_text(header+valid)
            check_summary(old, results)
            check_summary(new, results, old)
            for bad in [row+'\t2\t2\n', row+'\t1\t1\n', valid.replace('Wald\t0', 'Wald\t1')]:
                with self.subTest(row=bad), self.assertRaises(ValueError):
                    new.write_text(header+bad)
                    check_summary(new, results, old)

    def test_frozen_code_must_match_the_original_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pins = Path('community/raw/checksums.json')
            (root/pins).parent.mkdir(parents=True)
            shutil.copyfile(ROOT/pins, root/pins)
            snapshots = root/'archive/0.12.0-dev'
            shutil.copytree(ROOT/'archive/0.12.0-dev', snapshots)
            (snapshots/(FROZEN[-1]+'.snapshot')).write_text('changed')
            dest = root/'replay'
            dest.mkdir()
            with self.assertRaisesRegex(ValueError, 'original checksum'):
                prepare_archive(dest, root)
