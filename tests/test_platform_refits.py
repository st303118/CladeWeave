"""Distinguish numerical differences from changes in the reported results."""
import csv
from io import StringIO
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from community.raw.compare_platform import compare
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
