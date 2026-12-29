"""Independent-library preflight, model contrasts and paired report denominators."""
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import lineage_de as de
import raw_assembly as ra
import report_de
import sample_design


class Design(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.sheet = self.root/'samples.tsv'
        self.counts = self.root/'NumReads.tsv'
        self.lengths = self.root/'EffectiveLength.tsv'
        self.fit = self.root/'fit'
        self.report = self.root/'report'
        self.samples = [f's{i}' for i in range(9)]
        # The two treatment names would collide after R's make.names().
        self.arms = ['control']*3 + ['warm-1']*3 + ['warm.1']*3
        self.write_design()
        self.features = [f't{i}' for i in range(36)]
        def assignment(key):
            row = dict.fromkeys(de.FIELDS, '')
            row.update(id=key, channel='primary', lineage='group', genus='8', genus_reason='dna')
            return row.values()
        ranks = self.root/'assignments.tsv'
        de.write_tsv(ranks, de.FIELDS, map(assignment, self.features))
        de.save(self.root/'run.json', dict(output=de.digest(ranks), version=de.VERSION, queries=len(self.features)))
        rng = random.Random(8542)
        rows = []
        for i, key in enumerate(self.features):
            profile = [rng.randint(80, 120) for _ in self.samples]
            if i < 3:
                profile[3:6] = [x*6 for x in profile[3:6]]
                profile[6:] = [x/6 for x in profile[6:]]
            rows.append([key, *profile])
        de.write_tsv(self.counts, ['id', *self.samples], rows)
        de.write_tsv(self.lengths, ['id', *reversed(self.samples)],
                     ([k, *([300]*len(self.samples))] for k in reversed(self.features)))

    def run_fit(self):
        de.fit(self.root, 'genus', 'exploratory', self.sheet, self.counts, self.lengths, self.fit)

    def write_design(self, raw=False):
        text = 'sample\tcondition' + ('\tunit\tR1\tR2' if raw else '') + '\n'
        for name, condition in zip(self.samples, self.arms):
            text += f'{name}\t{condition}'
            if raw:
                text += f'\tu{name}\t{name}_1\t{name}_2'
            text += '\n'
        self.sheet.write_text(text)

    @unittest.skipUnless(shutil.which('Rscript'), 'Requires Rscript')
    def test_three_condition_fit(self):
        # Keep the Python-only suite usable without the optional model packages.
        check = subprocess.run(['Rscript', '--vanilla', '-e',
            'for (p in c("DESeq2","edgeR","statmod")) if (!nzchar(system.file(package=p))) quit(status=77)'])
        if check.returncode == 77:
            self.skipTest('Requires DESeq2, edgeR and statmod')
        check.check_returncode()
        self.run_fit()
        self.assertEqual((self.fit/'samples.tsv').read_bytes(), self.sheet.read_bytes())
        report_de.summarize(self.fit, self.report)
        pairs = list(de.table(self.report/'paired.tsv'))
        self.assertEqual(len(pairs), 2*len(self.features))
        for arm, sign in [('warm-1', 1), ('warm.1', -1)]:
            rows = [r for r in pairs if r['contrast'] == arm]
            self.assertEqual({r['id'] for r in rows}, set(self.features))
            self.assertEqual({r['baseline'] for r in rows}, {'control'})
            for row in rows:
                if row['id'] in self.features[:3]:
                    for method in ['primary', 'sensitivity']:
                        self.assertGreater(float(row[method+'_log2FC'])*sign, 1)

    def test_ambiguous_sheet_rejected_in_all_routes(self):
        for old, new in [('control', '"control"'), ('control', "'control'"), ('control', ''),
                         ('control', 'control '), ('control', ' control'), ('control', 'Control'),
                         ('s0', 's1'), ('s0', 'S1'), ('s0', 'Id'), ('s0', '../s0'),
                         ('sample\tcondition', 'condition\tsample')]:
            with self.subTest(new=new), patch.object(de.subprocess, 'run') as model:
                self.write_design()
                self.sheet.write_text(self.sheet.read_text().replace(old, new, 1))
                with self.assertRaises(ValueError):
                    de.matrices(self.sheet, self.root, self.root/'import')
                with self.assertRaises(ValueError):
                    self.run_fit()
                self.write_design(raw=True)
                self.sheet.write_text(self.sheet.read_text().replace(old, new, 1))
                with self.assertRaises(ValueError):
                    ra.manifest(self.sheet)
                model.assert_not_called()
                self.assertFalse(self.fit.exists())

    def test_insufficient_replication_before_model(self):
        for groups in [['base']*9, ['base']*7 + ['other']*2]:
            self.arms = groups
            self.write_design()
            with patch.object(de.subprocess, 'run') as model, self.assertRaisesRegex(ValueError, 'independent'):
                self.run_fit()
            model.assert_not_called()

    def test_raw_copied_mate_before_assembly(self):
        self.write_design(raw=True)
        for name in self.samples:
            for side in ('_1', '_2'):
                (self.root/(name+side)).write_text(name+side)
        shutil.copyfile(self.root/'s0_1', self.root/'s2_1')
        with patch.object(ra, 'versions', return_value={}), patch.object(ra, 'run') as command:
            with self.assertRaisesRegex(ValueError, 's0 R1 and s2 R1'):
                ra.assemble(self.sheet, self.root/'new', 'RF', 1, 1)
            command.assert_not_called()
        self.assertFalse((self.root/'new').exists())

    def test_import_and_reused_evidence(self):
        self.samples = self.samples[:6]
        self.write_design()
        for i, name in enumerate(self.samples):
            directory = self.root/name
            directory.mkdir()
            (directory/'quant.sf').write_text(
                'Name\tLength\tEffectiveLength\tTPM\tNumReads\n'
                f'a\t400\t201\t1\t{i}\nb\t500\t301\t1\t{i+1}\n')
        out = self.root/'valid'
        de.matrices(self.sheet, self.root, out)
        self.assertEqual(len(de.load(out/'run.json')['quant']), 6)
        source = self.root/'s0/quant.sf'
        other = self.root/'s1/quant.sf'
        for kind in ('symlink', 'hardlink', 'copy', 'same estimates'):
            with self.subTest(kind=kind):
                other.unlink()
                if kind == 'symlink':
                    other.symlink_to(source)
                elif kind == 'hardlink':
                    os.link(source, other)
                elif kind == 'copy':
                    shutil.copyfile(source, other)
                else:
                    other.write_text('Name\tLength\tEffectiveLength\tTPM\tNumReads\n'
                                     'b\t500\t301.0\t2\t1e0\na\t400\t201\t2\t-0\n')
                with self.assertRaisesRegex(ValueError, 's0 and s1'):
                    de.matrices(self.sheet, self.root, self.root/'reject')
                self.assertFalse((self.root/'reject').exists())

    def test_paired_profiles_and_direct_matrix_checks(self):
        rows = list(de.table(self.counts))
        for row in rows:
            row['s3'] = str(float(row['s0']))
        de.write_tsv(self.counts, list(rows[0]), (r.values() for r in rows))
        with patch.object(de.subprocess, 'run') as model, self.assertRaisesRegex(ValueError, 's0 and s3'):
            self.run_fit()
        model.assert_not_called()
        self.assertFalse(self.fit.exists())
        # Matching counts alone can be legitimate. The length columns are reversed.
        self.lengths.write_text(self.lengths.read_text().replace('\t300\n', '\t301\n', 1))
        de.validate_matrices(self.samples, self.features, self.counts, self.lengths)
        original = self.lengths.read_text()
        for old, new in [('s1', 's0'), ('s1', 'S1'), ('t1\t', 't0\t'), ('300', '0'),
                         ('300', 'NaN'), ('300', 'inf'), ('300', '300\t12')]:
            with self.subTest(new=new), self.assertRaises(ValueError):
                self.lengths.write_text(original.replace(old, new, 1))
                de.validate_matrices(self.samples, self.features, self.counts, self.lengths)

    def mock_fit(self, contrast='warm-1', skip=False):
        def write_fit(command, check):
            self.assertTrue(check)
            canonical, folder = command[4], command[7]
            self.assertNotEqual(canonical, self.sheet)
            self.assertEqual(sample_design.read_samples(canonical), sample_design.read_samples(self.sheet))
            folder.mkdir()
            de.write_tsv(folder/'groups.tsv', 'group selected eligible fitted reason'.split(),
                         [[8, 36, 0, 0, 'few_eligible'] if skip else [8, 36, 4, 1, 'ok']])
            tests = []
            if not skip:
                for arm in (contrast, 'warm.1'):
                    for method, values in [('QL', ['0.01', 'NA', '0.5', '0.9']),
                                           ('Wald', ['0.01', '0.4', 'NA', 'NA'])]:
                        for key, p in zip(self.features, values):
                            tests.append([key, 8, arm, method, 1.5, p, 'NA'])
            de.write_tsv(folder/'tests.tsv', 'id group contrast method lfc p adj'.split(), tests)
        with patch.object(de.subprocess, 'run', side_effect=write_fit):
            self.run_fit()

    def test_denominators_by_primary_method(self):
        self.mock_fit()
        for primary, n, m in [('QL', '3', '2'), ('Wald', '2', '3')]:
            out = self.root/primary
            report_de.summarize(self.fit, out, primary)
            rows = list(de.table(out/'summary.tsv'))
            self.assertEqual({r['contrast'] for r in rows}, {'warm-1', 'warm.1'})
            for row in rows:
                self.assertEqual(row['primary'], primary)
                self.assertEqual(row['eligible'], '4')
                self.assertEqual(row['tested'], n)
                self.assertEqual(row['primary_tested'], n)
                self.assertEqual(row['sensitivity_tested'], m)
                self.assertEqual(row['shared_same_direction'], '1')
            pairs = list(de.table(out/'paired.tsv'))
            self.assertEqual(sum(r['direction'] == 'unavailable' for r in pairs), 6)

    def test_empty_fit(self):
        self.mock_fit(skip=True)
        report_de.summarize(self.fit, self.report)
        for name in ['paired.tsv', 'summary.tsv']:
            self.assertFalse(list(de.table(self.report/name)))
        self.assertEqual(next(de.table(self.report/'skipped.tsv'))['reason'], 'few_eligible')

    def test_model_contrast_must_match_design(self):
        for bad in ['control', 'CONTROL', 'shift', '"warm-1"', '']:
            with self.subTest(contrast=bad), self.assertRaises(ValueError):
                self.mock_fit(contrast=bad)
            self.assertFalse(self.fit.exists())

    def test_report_rechecks_design_and_legacy_contrasts(self):
        self.mock_fit()
        receipt = self.fit/'run.json'
        meta = de.load(receipt)
        table = self.fit/'de.tsv'
        original = table.read_text()
        for bad in ['control', 'CONTROL', 'shift', '"warm-1"', '']:
            with self.subTest(contrast=bad), self.assertRaises(ValueError):
                table.write_text(original.replace('warm-1', bad))
                meta['outputs']['de.tsv'] = de.digest(table)
                de.save(receipt, meta)
                report_de.summarize(self.fit, self.report)
            self.assertFalse(self.report.exists())
        meta.pop('contrasts')
        meta['inputs'].pop('sample_design')
        meta['outputs'].pop('samples.tsv')
        table.write_text(original.replace('warm-1', 'control'))
        meta['outputs']['de.tsv'] = de.digest(table)
        de.save(receipt, meta)
        with self.assertRaisesRegex(ValueError, 'distinct'):
            report_de.summarize(self.fit, self.report)


if __name__ == '__main__':
    unittest.main()
