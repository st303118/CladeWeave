"""Offline checks for the Linux and macOS installations."""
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


class Installer(unittest.TestCase):
    def test_locks(self):
        checked = {}
        for line in (ENV / 'locks.sha256').read_text().splitlines():
            digest, name = line.split()
            target = name.split('-', 1)[1].removesuffix('.lock.txt')
            self.assertIn(target, ('linux-64', 'osx-64', 'osx-arm64'))
            self.assertNotIn(name, checked)
            path = ENV / name
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), digest)
            records = [s for s in path.read_text().splitlines() if not s.startswith('#')]
            self.assertEqual(records.pop(0), '@EXPLICIT')
            packages = {}
            for entry in records:
                self.assertRegex(entry, r'^https://conda\.anaconda\.org/(bioconda|conda-forge)/'
                                        rf'({target}|noarch)/[\w.+-]+\.(conda|tar\.bz2)#[0-9a-f]{{64}}$')
                pkg, version, build = entry.rsplit('/', 1)[1].rsplit('-', 2)
                self.assertNotIn(pkg, packages)
                packages[pkg] = version
            checked[name] = packages
        self.assertEqual(set(checked), {p.name for p in ENV.glob('*.lock.txt')})
        self.assertEqual(len(checked), 6)
        for system, cpu in [('Linux', 'x86_64'), ('Darwin', 'arm64'), ('Darwin', 'x86_64')]:
            target, tools, stats, salmon = VERIFY.layout(system, cpu)
            assembly = checked[f'{tools}-{target}.lock.txt']
            models = checked[f'{stats}-{target}.lock.txt']
            self.assertEqual(checked[f'{salmon}-{target}.lock.txt']['salmon'], '1.10.3')
            self.assertEqual(assembly['trinity'], '2.15.2')
            for pkg in ('python', 'numpy', 'openjdk', 'perl', 'samtools', 'bowtie2'):
                self.assertIn(pkg, assembly)
            self.assertIn('llvm-openmp' if system == 'Darwin' else 'gxx_impl_linux-64', assembly)
            for pkg in ('diamond', 'minimap2', 'fastp', 'r-base', 'r-statmod'):
                self.assertIn(pkg, models)
            self.assertEqual(models['bioconductor-deseq2'], '1.50.2')
            self.assertEqual(models['bioconductor-edger'], '4.10.7')

    def test_distinct_architectures(self):
        self.assertEqual(VERIFY.layout('Darwin', 'arm64')[0], 'osx-arm64')
        self.assertEqual(VERIFY.layout('Darwin', 'x86_64')[0], 'osx-64')
        self.assertEqual(VERIFY.layout('Linux', 'x86_64')[0], 'linux-64')
        with self.assertRaises(SystemExit):
            VERIFY.layout('Linux', 'aarch64')

    def test_installer_syntax(self):
        for path in (ROOT / 'install.sh', ENV / 'install-macos.sh'):
            subprocess.run(['bash', '-n', path], check=True, timeout=10)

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
            if platform.system() == 'Darwin' or (platform.system() == 'Linux' and platform.machine() == 'x86_64'):
                self.assertIn('already exists', result.stderr)
            else:
                self.assertIn('Linux x86_64', result.stderr)
            self.assertEqual(list(path.iterdir()), [path / 'keep'])
            self.assertEqual((path / 'keep').read_text(), 'untouched')


if __name__ == '__main__':
    unittest.main()
