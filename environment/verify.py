"""Check an activated installation against both explicit lock files."""
import json
import os
import platform
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def check_metadata(directory, lock):
    expected = {}
    for line in lock.read_text().splitlines():
        if line.startswith("https://"):
            url, digest = line.split("#")
            expected[url.rsplit("/", 1)[1]] = digest
    actual = {}
    for path in (directory / "conda-meta").glob("*.json"):
        info = json.loads(path.read_text())
        actual[info["fn"]] = info["sha256"]
    if not expected or actual != expected:
        bad = set(actual.items()) ^ set(expected.items())
        raise SystemExit(f"Package records differ from {lock.name}: {sorted({k for k, v in bad})}")
    print(f"{directory.name}: {len(expected)} package records match {lock.name}")


def check_dispatcher(binary):
    """Two workers must overlap. A second invocation must skip both commands."""
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        (work / "probe.py").write_text("""from pathlib import Path
import sys, time
me, other = sys.argv[1:]
Path(me).touch(exist_ok=False)
deadline = time.monotonic() + 5
while not Path(other).exists():
    if time.monotonic() > deadline:
        raise SystemExit("Second worker did not start")
    time.sleep(0.02)
Path(me + ".done").touch(exist_ok=False)
""")
        commands = ["python3 probe.py a b", "python3 probe.py b a"]
        (work / "commands").write_text("\n".join(commands) + "\n")
        args = [binary, "-c", "commands", "-CPU", "2", "-v"]
        for attempt in range(2):
            result = subprocess.run(args, cwd=work, text=True, capture_output=True, timeout=30)
            if result.returncode:
                raise SystemExit("ParaFly test failed: " + (result.stdout + result.stderr)[-500:])
            completed = (work / "commands.completed").read_text().splitlines()
            if sorted(completed) != sorted(commands) or not all(
                    (work / name).is_file() for name in ("a.done", "b.done")):
                raise SystemExit("ParaFly failed to complete both commands")
            if attempt and "Number of Commands: 0" not in result.stdout + result.stderr:
                raise SystemExit("ParaFly did not skip completed commands")
    print("ParaFly: two simultaneous workers, zero commands on restart")


def layout(system, machine):
    if system == "Linux" and machine == "x86_64":
        return "linux-64", "stack", "stack", "salmon"
    if system == "Darwin" and machine in ("arm64", "x86_64"):
        target = "osx-arm64" if machine == "arm64" else "osx-64"
        return target, "assembly", "models", "assembly"
    raise SystemExit(f"Unsupported environment: {system} {machine}")


def verify(root):
    target, assembly, models, salmon = layout(platform.system(), platform.machine())
    for name in sorted({assembly, models, salmon}):
        check_metadata(root / name, HERE / f"{name}-{target}.lock.txt")
    commands = ["python3", "diamond", "minimap2", "salmon", "fastp", "Trinity",
                "Rscript", "java", "perl", "jellyfish", "samtools", "bowtie2", "ParaFly"]
    locations = dict.fromkeys(("diamond", "minimap2", "fastp", "Rscript"), models)
    locations["salmon"] = salmon
    for name in commands:
        expected = root / locations.get(name, assembly)
        path = shutil.which(name)
        if not path or expected not in Path(path).resolve().parents:
            raise SystemExit(f"Expected {name} from {expected}, found {path}")
    if Path(sys.prefix).resolve() != root / assembly:
        raise SystemExit("Activate the CladeWeave environment before checking it.")
    if subprocess.check_output(["salmon", "--version"], text=True).strip() != "salmon 1.10.3":
        raise SystemExit("Trinity requires the pinned Salmon executable.")
    if target.startswith("osx-"):
        # Trinity's normalization step loads the threaded Perl and DB_File
        # bindings together. Finding the Perl executable alone misses ABI errors.
        with tempfile.TemporaryDirectory() as work:
            subprocess.run(["perl", "-Mthreads", "-MDB_File", "-e", """
                tie my %db, 'DB_File', 'test.db', O_RDWR|O_CREAT, 0600, $DB_HASH or die $!;
                $db{key} = 'value';
                die 'DB_File read failed' unless $db{key} eq 'value';
                untie %db;
            """], cwd=work, check=True, timeout=20)
        print("Trinity: threaded Perl and DB_File read/write passed")
    check_dispatcher(root / "bin" / "ParaFly.openmp")
    subprocess.run(["Rscript", "--vanilla", "-e", """
        pkgs <- c("DESeq2", "edgeR", "statmod")
        paths <- normalizePath(find.package(pkgs))
        stopifnot(all(startsWith(paths, paste0(commandArgs(TRUE)[1], "/"))))
    """, str(root / models)], check=True)


if __name__ == "__main__":
    if not os.environ.get("CLADEWEAVE_ENV"):
        raise SystemExit("Source activate.sh first.")
    verify(Path(os.environ["CLADEWEAVE_ENV"]).resolve())
