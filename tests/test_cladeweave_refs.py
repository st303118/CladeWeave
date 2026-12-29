"""Small offline fixtures for reference construction and preflight checks."""
from contextlib import redirect_stderr
import gzip
import io
import json
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import cladeweave_refs as refs
from lineage_de import Tree


DNA = 'ATG' + 'GCC' * 98 + 'TAA'


def cds(accession, sequence=DNA, flags=''):
    return (f'>local [protein=chloroplast example] [protein_id={accession}] '
            f'{flags}[gbkey=CDS]\n{sequence}\n')


class References(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.manifest = self.root / 'custom.json'
        self.out = self.root / 'refs'
        self.inputs = self.root / 'inputs'
        self.data = refs.load_manifest(refs.DEFAULT)
        self.rows = self.data['sources'] = [self.data['sources'][i] for i in (0, 1, 5)]
        # Use distinct, invented IDs for the artificial CDS files.
        for i, row in enumerate(self.rows):
            assembly = f'GCF_00000000{i}.1' if i < 2 else 'GCA_000000002.1'
            row.update(assembly=assembly, directory=assembly + '_demo')
            self.write(i, cds(['XP_00001.1', 'XP_00002.1', 'TST00003.1'][i]))

    def write(self, i, text):
        row = self.rows[i]
        file = self.inputs / row['assembly'] / refs.CDS
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_bytes(gzip.compress(text.encode()))
        row.update(bytes=file.stat().st_size, sha256=refs.digest(file))
        return file

    def build(self):
        self.manifest.write_text(json.dumps(self.data))
        with redirect_stderr(io.StringIO()):
            return refs.build(self.out, self.inputs, self.manifest, refs.DEFAULT.parent)

    def test_bundled_release(self):
        self.assertEqual(refs.digest(refs.DEFAULT), refs.COMPACT_SHA256)
        data = refs.load_manifest(refs.DEFAULT)
        for name, sha in data['taxonomy'].items():
            self.assertEqual(refs.digest(refs.DEFAULT.parent / name), sha)
        tree = Tree(refs.DEFAULT.parent)
        self.assertEqual(sum(s['bytes'] for s in data['sources']), 36946702)
        self.assertEqual(tree.ancestor(3702, 'class'), 3398)
        self.assertEqual(tree.ancestor(2769, 'phylum'), 2763)
        for row in data['sources']:
            self.assertEqual(tree.label(row['taxid']), row['lineage'])
        self.assertIn('/GCF/000/091/205/GCF_000091205.1_ASM9120v1/', refs.source_url(data['sources'][0]))
        with self.assertRaisesRegex(ValueError, 'pinned release'):
            refs.check_compact(dict(refs.COMPACT_FASTA, **{'manifest.json': refs.COMPACT_SHA256, 'base.faa': 'x'}))

    def test_build_verified_nested_pairs(self):
        with patch.object(refs.subprocess, 'run', side_effect=AssertionError('Unexpected download')):
            info = self.build()
            self.assertEqual(refs.check_references(self.out, refs.DEFAULT.parent, self.manifest), info)
        self.assertEqual(set(info['output_sha256']), set(refs.OUTPUTS))
        for suffix in ('faa', 'fna'):
            base = (self.out / ('base.' + suffix)).read_bytes()
            broad = (self.out / ('broad.' + suffix)).read_bytes()
            self.assertTrue(broad.startswith(base))
            self.assertEqual((base.count(b'>'), broad.count(b'>')), (2, 3))
        aa = list(refs.proteins(self.out / 'broad.faa'))
        nt = list(refs.proteins(self.out / 'broad.fna'))
        for (header, protein), (ident, dna), row in zip(aa, nt, self.rows):
            accession, taxid, name, organism, _, kind = refs.parse_header(header)
            self.assertEqual((taxid, organism), (row['taxid'], row['organism']))
            self.assertEqual(name, 'chloroplast example')
            self.assertEqual(kind, 'ref' if row['panel'] == 'base' else 'gb')
            self.assertEqual(ident, f'cds_{accession} taxid={taxid}')
            self.assertEqual((dna, protein), (DNA, 'M' + 'A' * 98))
        with self.assertRaisesRegex(ValueError, 'Output exists'):
            self.build()
        with self.assertRaisesRegex(ValueError, 'Different reference manifest'):
            refs.verify(self.out, refs.DEFAULT)
        (self.out / 'base.fna').write_bytes(b'changed')
        with self.assertRaisesRegex(ValueError, 'Changed reference file'):
            refs.check_references(self.out)

    def test_filter_accounting(self):
        self.write(0, cds('XP_00001.1') + cds('XP_00004.1', flags='[pseudo=true] ')
                   + cds('XP_00005.1', 'ATGTAA') + cds('XP_00006.1', DNA[:-3] + 'GTT')
                   + cds('XP_00007.1', DNA[:3] + 'TGA' + DNA[6:]))
        counts = self.build()['sources'][self.rows[0]['assembly']]
        self.assertEqual(counts, {'read': 5, 'pairs': 1, 'bases': 300, 'annotation_excluded': 1,
                                  'sequence_excluded': 1, 'stop_excluded': 2})

    def test_bad_source_and_no_partial_output(self):
        self.rows[0]['sha256'] = 'a' * 64
        with self.assertRaisesRegex(ValueError, 'checksum mismatch'):
            self.build()
        self.assertFalse(self.out.exists())
        self.assertFalse(list(self.root.glob('.envrna-*')))
        self.write(0, cds('XP_00002.1', DNA.replace('GCC', 'AAA')))
        with self.assertRaisesRegex(ValueError, 'Repeated protein accession'):
            self.build()
        self.write(0, cds('XP_00001.1', 'ATG'))
        with self.assertRaisesRegex(ValueError, 'No eligible CDS'):
            self.build()
        self.write(0, cds('XP_00001.1', 'ATG!'))
        with self.assertRaisesRegex(ValueError, 'Invalid DNA'):
            self.build()
        self.assertFalse(self.out.exists())

    def test_rejects_bad_taxonomy_and_sources_before_fetch(self):
        with patch.object(refs, 'fetch', side_effect=AssertionError('Unexpected fetch')):
            for field, value in [('assembly', '../GCF_123456789.1'), ('directory', 'a/../../../x'),
                                 ('taxid', 999999), ('lineage', 'green_plants'), ('bytes', 2**32),
                                 ('organism', 'name\n>spoof'), ('sha256', 'bogus')]:
                with self.subTest(field=field):
                    old = self.rows[0][field]
                    self.rows[0][field] = value
                    with self.assertRaises(ValueError):
                        self.build()
                    self.rows[0][field] = old
            self.data['taxonomy']['nodes.dmp'] = '0' * 64
            with self.assertRaisesRegex(ValueError, 'Checksum mismatch for nodes.dmp'):
                self.build()
        self.assertFalse(self.out.exists())

    def test_network_limit_and_download_integrity(self):
        row = self.rows[0]
        dest = self.root / refs.CDS

        def fake_curl(cmd, check):
            self.assertTrue(check)
            self.assertEqual(cmd[cmd.index('--max-filesize') + 1], str(row['bytes']))
            self.assertEqual(cmd[-1], refs.source_url(row))
            Path(cmd[cmd.index('--output') + 1]).write_bytes(b'x' * row['bytes'])

        with patch.object(refs.subprocess, 'run', side_effect=fake_curl):
            with self.assertRaisesRegex(ValueError, 'checksum mismatch'):
                refs.fetch(row, dest, None)
        with patch.object(refs, 'MAX_BASES', 899):
            with self.assertRaisesRegex(ValueError, 'single-index'):
                self.build()

    def test_external_pair_checks_with_separate_taxonomy(self):
        info = self.build()
        external = self.root / 'external'
        external.mkdir()
        for name in refs.COMPACT_FASTA:
            shutil.copyfile(self.out / name, external / name)
        result = refs.check_references(external, self.out)
        self.assertEqual(result['output_sha256']['base.faa'], info['output_sha256']['base.faa'])
        path = external / 'broad.fna'
        good = path.read_text()
        for text, reason in [(good.replace('GCC', 'GCT'), 'must extend'),
                             (good + good, 'Repeated identifier'),
                             (good.replace('taxid=2769', 'taxid=999999'), 'Unknown taxid'),
                             (good.replace('taxid=2769', 'taxid=2769 taxid=2'), 'Invalid nucleotide')]:
            path.write_text(text)
            with self.assertRaisesRegex(ValueError, reason):
                refs.check_references(external, self.out)


if __name__ == '__main__':
    unittest.main()
