#!/bin/bash
# Called by install.sh. Use only system tools until both prefixes exist.
set -euo pipefail
export PATH=/usr/bin:/bin:/usr/sbin:/sbin
die() { printf '%s\n' "$*" >&2; exit 1; }
[[ $# == 1 && -n $1 ]] || die 'Usage: bash install.sh /path/to/new-directory'
[[ ! -e $1 && ! -L $1 ]] || die "Choose a new directory. This path already exists: $1"
arch=$(uname -m)
if [[ $arch == x86_64 && $(sysctl -in sysctl.proc_translated 2>/dev/null || true) == 1 ]]; then
    die 'Open a native Apple silicon terminal and rerun the installer without Rosetta.'
fi
case "$arch" in
    arm64)
        platform=osx-arm64
        digest=9288bb5412a65b1f71ee0651292750fe53c91bd49561707a5d4d164d6afdeb6f ;;
    x86_64)
        platform=osx-64
        digest=535116f6c9ef426f43ca9500615954951fc6f0664f98d43f0d20bc02d6ee8acf ;;
    *) die "Unsupported Mac architecture: $arch" ;;
esac
xcode-select -p >/dev/null 2>&1 && xcrun --show-sdk-path >/dev/null ||
    die 'Install the Apple Command Line Tools with xcode-select --install, then retry.'
here=$(cd "$(dirname "$0")" && pwd -P)
[[ -f "$here/../check_environment.py" ]] || die 'Use a complete CladeWeave checkout.'
(cd "$here" && shasum -a 256 -c locks.sha256)
target=$1
[[ $target == /* ]] || target="$PWD/$target"
[[ $target =~ ^/[A-Za-z0-9_./+-]+$ ]] || die 'Choose a path without spaces or special characters.'
mkdir -p "$(dirname "$target")"
prefix=$(cd "$(dirname "$target")" && pwd -P)/$(basename "$target")
[[ $prefix =~ ^/[A-Za-z0-9_./+-]+$ && ${#prefix} -le 150 ]] ||
    die 'Choose a path of at most 150 characters without spaces or special characters.'
mkdir "$prefix"
cd "$prefix"
trap 'echo "Installation incomplete in $prefix. See the error above and use a fresh directory to retry." >&2' ERR
unset PYTHONPATH PYTHONHOME R_HOME R_LIBS R_LIBS_SITE R_LIBS_USER PERL5LIB JAVA_HOME JAVA_CMD
unset CONDA_PREFIX CONDA_DEFAULT_ENV CONDA_PKGS_DIRS CONDA_ENVS_PATH CONDA_SUBDIR
export MAMBA_ROOT_PREFIX="$prefix/mamba" PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
bootstrap=micromamba-2.10.0-1.tar.bz2
curl -q --proto '=https' --proto-redir '=https' -fsSL --retry 3 --connect-timeout 20 --max-time 300 \
    "https://conda.anaconda.org/conda-forge/$platform/$bootstrap" -o "$bootstrap"
echo "$digest  $bootstrap" | shasum -a 256 -c -
tar -xjf "$bootstrap" bin/micromamba
for part in models assembly; do
    bin/micromamba --no-rc create -y --platform "$platform" -p "$prefix/$part" \
        -f "$here/$part-$platform.lock.txt"
done

# Use the DE packages from models. Trinity also pulls in an older R.
cat > activate.pending <<EOF
export CLADEWEAVE_ENV='$prefix'
export PATH="$prefix/bin:$prefix/models/bin:$prefix/assembly/bin/trinity-plugins/BIN:$prefix/assembly/lib/jvm/bin:$prefix/assembly/bin:\$PATH"
unset PYTHONHOME PYTHONPATH R_HOME R_LIBS R_LIBS_SITE PERL5LIB JAVA_HOME JAVA_CMD
export PYTHONNOUSERSITE=1 R_LIBS_USER=/dev/null R_PROFILE_USER=/dev/null R_ENVIRON_USER=/dev/null
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
EOF
# The ARM site copy of DB_File crashes on import. Use the pinned Perl
# distribution's own DB_File and XS bundle together.
if [[ $platform == osx-arm64 ]]; then
    echo "export PERL5LIB='$prefix/assembly/lib/perl5/5.32/core_perl'" >> activate.pending
fi
src="$prefix/assembly/bin/trinity-plugins/ParaFly/src"
# Adapt only the command launcher in a separate copy of the locked source.
echo "db5c1e3ee07698c012611b8c462c92d8876babc0bc473f5bc1983d7a695dd150  $src/ParaFly.cpp" | shasum -a 256 -c -
sed 's/ret = system(command.c_str());/ret = cladeweave_run(command.c_str());/' "$src/ParaFly.cpp" > ParaFly-macos.cpp
grep -Fq 'ret = cladeweave_run(command.c_str());' ParaFly-macos.cpp
/usr/bin/xcrun clang++ -arch "$arch" -std=c++11 -O2 -Xpreprocessor -fopenmp \
    -include "$here/macos_spawn.hpp" -I"$src" -I"$prefix/assembly/include" \
    ParaFly-macos.cpp "$src/argProcessor.cpp" \
    -L"$prefix/assembly/lib" -lomp -Wl,-rpath,"$prefix/assembly/lib" \
    -o "$prefix/bin/ParaFly.openmp"
source ./activate.pending
python3 -B "$here/verify.py"
python3 -B "$here/../check_environment.py" --raw
mv activate.pending activate.sh
printf '\nIn each new terminal, run\n  source %s/activate.sh\n' "$prefix"
