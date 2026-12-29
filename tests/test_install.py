"""Offline checks for the published Linux installation."""
import hashlib
import importlib.util
import json
from pathlib import Path
import platform
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
ENV = ROOT / 'environment'
SPEC = importlib.util.spec_from_file_location('verify_install', ENV / 'verify.py')
VERIFY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(VERIFY)


class LinuxInstall(unittest.TestCase):
    def test_locks(self):
        checked = {}
        for line in (ENV / 'locks.sha256').read_text().splitlines():
            digest, name = line.split()
            path = ENV / name
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), digest)
            records = [s for s in path.read_text().splitlines() if not s.startswith('#')]
            self.assertEqual(records.pop(0), '@EXPLICIT')
            packages = {}
            for entry in records:
                self.assertRegex(entry, r'^https://conda\.anaconda\.org/(bioconda|conda-forge)/'
                                        r'(linux-64|noarch)/[\w.+-]+\.(conda|tar\.bz2)#[0-9a-f]{64}$')
                pkg, version, build = entry.rsplit('/', 1)[1].rsplit('-', 2)
                self.assertNotIn(pkg, packages)
                packages[pkg] = version
            checked[name] = packages
        self.assertEqual(set(checked), {'salmon-linux-64.lock.txt', 'stack-linux-64.lock.txt'})
        self.assertEqual(checked['salmon-linux-64.lock.txt']['salmon'], '1.10.3')
        stack = checked['stack-linux-64.lock.txt']
        for pkg in ('python', 'numpy', 'fastp', 'trinity', 'openjdk', 'perl', 'samtools',
                    'diamond', 'minimap2', 'gxx_impl_linux-64', 'r-base', 'bioconductor-edger',
                    'bioconductor-deseq2', 'r-statmod'):
            self.assertIn(pkg, stack)

    def test_changed_installation(self):
        with tempfile.TemporaryDirectory() as temp:
            base = Path(temp)
            meta = base / 'conda-meta'
            meta.mkdir()
            lock = base / 'test.lock'
            digest = 'a' * 64
            lock.write_text('@EXPLICIT\nhttps://example.org/item.conda#' + digest + '\n')
            record = meta / 'item.json'
            record.write_text(json.dumps(dict(fn='item.conda', sha256=digest)))
            VERIFY.check_metadata(base, lock)
            for value in [dict(fn='item.conda', sha256='b' * 64), dict(fn='other', sha256=digest)]:
                record.write_text(json.dumps(value))
                with self.assertRaises(SystemExit):
                    VERIFY.check_metadata(base, lock)
            record.unlink()
            with self.assertRaises(SystemExit):
                VERIFY.check_metadata(base, lock)

    def test_install_refuses_existing_directory(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)
            (path / 'keep').write_text('untouched')
            result = subprocess.run(['bash', ROOT / 'install.sh', path], capture_output=True,
                                    text=True, timeout=10)
            self.assertNotEqual(result.returncode, 0)
            if platform.system() == 'Linux' and platform.machine() == 'x86_64':
                self.assertIn('already exists', result.stderr)
            else:
                self.assertIn('Linux x86_64', result.stderr)
            self.assertEqual(list(path.iterdir()), [path / 'keep'])
            self.assertEqual((path / 'keep').read_text(), 'untouched')


if __name__ == '__main__':
    unittest.main()
