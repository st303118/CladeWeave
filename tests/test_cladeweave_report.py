"""Offline checks using small tables in the two workflow layouts."""
from html.parser import HTMLParser
from pathlib import Path
import re
import sys
import tempfile
import unittest
from urllib.parse import unquote
from xml.etree import ElementTree

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cladeweave_report import render
from cladeweave_version import __version__


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links, self.ids, self.tags = [], set(), set()

    def handle_starttag(self, tag, attrs):
        self.tags.add(tag)
        for name, value in attrs:
            if name == 'href':
                self.links.append(value)
            if name == 'id':
                self.ids.add(value)


class Report(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name) / 'run #1 & <sample>'
        self.out = Path(work.name) / 'reports' / 'index.html'
        self.catalog = 'classification/summary/transcripts.tsv'
        self.write(self.catalog, 'transcript_id\tlength_nt\tlineage\tcoding_candidate\trecovery_candidate\n'
                   'a\t800\tgreen_plants\t\t\nb\t900\tgreen_plants\t\t\nc\t700\tunresolved\t\tgreen_plants\n'
                   'd\t650\tunresolved\tgreen_plants\t\ne\t600\tunresolved\t\t\n')
        self.matrix = 'id\ts2\ts1\na\t90\t10\nb\t10\t20\nc\t100\t60\nd\t0\t10\ne\t0\t0\n'

    def write(self, relative, text):
        path = self.root / relative
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_text(text, encoding='utf-8')

    def report(self):
        self.assertEqual(render(self.root, self.out), self.out)
        page = self.out.read_text(encoding='utf-8')
        html = Links()
        html.feed(page)
        self.assertFalse({'script', 'link', 'img', 'iframe'} & html.tags)
        self.assertTrue(html.links)
        for url in html.links:
            if url.startswith('#'):
                self.assertIn(url[1:], html.ids)
            else:
                self.assertTrue((self.out.parent / unquote(url)).is_file(), url)
        for svg in re.findall('<svg.*?</svg>', page, flags=re.S):
            chart = ElementTree.fromstring(svg)
            self.assertEqual(chart.get('role'), 'img')
            self.assertTrue(chart.get('aria-label'))
        return page

    def model(self, mode='focal', feature='a'):
        folder = f'analysis/{mode}_report/'
        self.write(folder + 'paired.tsv',
                   'id\ttaxid\tbaseline\tcontrast\tprimary_log2FC\tprimary_report_bh\tsensitivity_p\n'
                   f'{feature}\t101\tbase\tshift\t2.5\t0\t0.1\nb\t101\tbase\tshift\tNA\tNA\t0.3\n')
        self.write(folder + 'summary.tsv', 'taxid\tcontrast\teligible\tprimary\ttested\tcalls\tsensitivity\t'
                   'sensitivity_calls\tshared_same_direction\tprimary_tested\tsensitivity_tested\n'
                   '101\tshift\t2\tQL\t1\t1\tWald\t0\t0\t1\t2\n')

    def test_classification_only_and_escaped_content(self):
        self.write('classification/summary/summary.json', '{"target":"</p><script>","mode":"both"}')
        page = self.report()
        self.assertIn('CladeWeave v' + __version__, page)
        self.assertIn('&lt;sample&gt;', page)
        self.assertIn('&lt;/p&gt;&lt;script&gt;', page)
        self.assertIn('run%20%231%20%26%20%3Csample%3E', page)
        for label, count in [('Primary', 2), ('green_plants', 2), ('Coding only', 1),
                             ('Recovery only', 1), ('Unresolved', 1)]:
            self.assertIn(f'{label}</th><td>{count}</td>', page)
        self.assertNotIn('Differential expression', page)
        self.assertNotIn('Expression heatmap', page)

    def test_paired_read_report(self):
        self.write('assembly/samples.tsv', 'sample\tcondition\ns1\tbase\ns2\tshift\n')
        self.write('assembly/qc.tsv', 'sample\traw_pairs\tkept_pairs\ns1\t150\t120\ns2\t250\t250\n')
        self.write('quant/quant.tsv', 'sample\tkept_pairs\tmapped_pairs\tformat\tcompatible_ratio\n'
                   's1\t120\t100\tISR\t0.975\ns2\t250\t200\tISR\t0.95\n')
        self.write('quant/matrices/NumReads.tsv', self.matrix)
        self.model('focal')
        self.model('exploratory')
        page = self.report()
        self.assertIn('80.0%', page)
        self.assertIn('83.3%', page)
        self.assertIn('97.5%', page)
        self.assertEqual(page.count('<svg'), 2)
        self.assertIn('within the focal taxon', page)
        self.assertIn('across all fitted taxa', page)
        self.assertIn('QL tested', page)
        self.assertIn('Wald tested', page)
        self.assertIn('1 higher and 0 lower', page)
        self.assertIn('Expression heatmap', page)
        self.assertLess(page.index('s1 (base)'), page.index('s2 (shift)'))
        self.assertLess(page.index('100,000.00'), page.index('450,000.00'))

    def test_matrix_only_and_missing_groups(self):
        self.write('analysis/matrices/NumReads.tsv', self.matrix)
        self.write('analysis/analysis.json', '{"analyses":{"focal":{"status":"no_target_assignments"},'
                   '"exploratory":{"status":"no_estimable_groups"}}}')
        self.write('analysis/exploratory_report/skipped.tsv',
                   'taxid\tselected\teligible\treason\n101\t2\t1\tfew_eligible\n')
        page = self.report()
        self.assertIn('No primary transcripts matched', page)
        self.assertIn('No estimable groups', page)
        self.assertIn('few eligible', page)
        self.assertNotIn('<svg', page)
        self.assertIn('most estimated fragments', page)
        self.assertIn('s2', page)

    def test_preassembled_with_external_sheet_and_one_mode(self):
        self.write('samples.tsv', 'sample\tcondition\ns1\tbase\ns2\tshift\n')
        self.write('analysis/matrices/NumReads.tsv', self.matrix)
        self.model('exploratory')
        page = self.report()
        self.assertIn('Exploratory analysis', page)
        self.assertNotIn('Focal analysis', page)
        self.assertNotIn('Raw pairs', page)
        self.assertEqual(page.count('<svg'), 1)

    def test_never_replace_a_report_or_follow_a_dangling_link(self):
        page = self.report()
        with self.assertRaises(FileExistsError):
            render(self.root, self.out)
        self.assertEqual(self.out.read_text(encoding='utf-8'), page)
        link = self.root / 'result.html'
        link.symlink_to('missing')
        with self.assertRaises(FileExistsError):
            render(self.root, link)
        self.assertFalse((self.root / 'missing').exists())

    def test_reject_mixed_results(self):
        self.model(feature='c')
        with self.assertRaisesRegex(ValueError, 'nonprimary'):
            render(self.root, self.out)
        self.assertFalse(self.out.exists())

    def test_inconsistent_matrices(self):
        self.write('samples.tsv', 'sample\tcondition\ns1\tbase\ns2\tshift\n')
        for matrix in (self.matrix.replace('s2', 's3'), self.matrix.replace('90', 'NaN'),
                       self.matrix.replace('b\t', 'a\t'), self.matrix.split('e\t')[0]):
            with self.subTest(matrix=matrix):
                self.write('analysis/matrices/NumReads.tsv', matrix)
                with self.assertRaises(ValueError):
                    render(self.root, self.out)
                self.assertFalse(self.out.exists())


if __name__ == '__main__':
    unittest.main()
