#!/usr/bin/env bash
# Install CladeWeave's dependencies in a new, user-owned directory.
set -euo pipefail

die() { printf '%s\n' "$*" >&2; exit 1; }
[[ $# == 1 && -n $1 ]] || die 'Usage: bash install.sh /path/to/new-directory'
if [[ $(uname -s) == Darwin ]]; then
    exec /bin/bash "$(dirname "$0")/environment/install-macos.sh" "$1"
fi
[[ $(uname -s) == Linux && $(uname -m) == x86_64 ]] ||
    die 'Use Linux x86_64 or macOS on Apple silicon or Intel.'
export PATH=/usr/bin:/bin
for tool in curl tar bzip2 sha256sum realpath getconf; do
    command -v "$tool" >/dev/null || die "Missing prerequisite: $tool"
done
glibc=$(getconf GNU_LIBC_VERSION) || die 'This build requires glibc 2.28 or later.'
[[ $glibc =~ ^glibc[[:space:]]2\.([0-9]+)$ && ${BASH_REMATCH[1]} -ge 28 ]] ||
    die "This build requires glibc 2.28 or later (found $glibc)."
source_dir=$(cd "$(dirname "$0")" && pwd -P)
[[ ! -e $1 && ! -L $1 ]] || die "Choose a new directory. This path already exists: $1"
prefix=$(realpath -m -- "$1")
[[ $prefix =~ ^/[A-Za-z0-9_./+-]+$ && ${#prefix} -le 150 ]] ||
    die 'Use a short installation path (at most 150 characters) without spaces or special characters.'
[[ -f "$source_dir/check_environment.py" ]] || die 'Run the installer from a complete CladeWeave checkout.'
(
    cd "$source_dir/environment"
    sha256sum -c locks.sha256
)
mkdir -p -- "$(dirname "$prefix")"
mkdir -- "$prefix"
cd "$prefix"
trap 'echo "Installation incomplete in $prefix. See the error above. Use a fresh path for another attempt." >&2' ERR
unset PYTHONPATH PYTHONHOME R_HOME R_LIBS R_LIBS_SITE R_LIBS_USER PERL5LIB JAVA_HOME JAVA_CMD
unset CONDA_PREFIX CONDA_DEFAULT_ENV CONDA_PKGS_DIRS CONDA_ENVS_PATH CONDA_SUBDIR
export MAMBA_ROOT_PREFIX="$prefix/mamba" PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

bootstrap=micromamba-2.10.0-1.tar.bz2
curl -q --proto '=https' --proto-redir '=https' -fsSL --retry 3 --connect-timeout 20 --max-time 300 \
    "https://conda.anaconda.org/conda-forge/linux-64/$bootstrap" -o "$bootstrap"
echo "ac4e93e4e20c41525042e7c789efc6a3a615a954dfed52afebe83ddafe4199ad  $bootstrap" | sha256sum -c -
tar -xjf "$bootstrap" bin/micromamba

# Only expose the compatible Salmon from the second prefix.
for name in salmon stack; do
    bin/micromamba --no-rc create -y -p "$prefix/$name" \
        -f "$source_dir/environment/$name-linux-64.lock.txt"
done
ln -s ../salmon/bin/salmon bin/salmon

cat > activate.pending <<EOF
export CLADEWEAVE_ENV='$prefix'
export PATH="$prefix/bin:$prefix/stack/bin/trinity-plugins/BIN:$prefix/stack/bin:\$PATH"
unset PYTHONHOME PYTHONPATH R_HOME R_LIBS R_LIBS_SITE PERL5LIB JAVA_HOME JAVA_CMD
export PYTHONNOUSERSITE=1 R_LIBS_USER=/dev/null R_PROFILE_USER=/dev/null R_ENVIRON_USER=/dev/null
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
EOF
source ./activate.pending

# The packaged ParaFly lacks OpenMP. Leave it intact for stock Trinity runs.
src="$prefix/stack/bin/trinity-plugins/ParaFly/src"
"$prefix/stack/bin/x86_64-conda-linux-gnu-g++" -O2 -std=c++11 -fopenmp \
    "$src/ParaFly.cpp" "$src/argProcessor.cpp" -Wl,-rpath,"$prefix/stack/lib" \
    -o "$prefix/bin/ParaFly.openmp"
python3 -B "$source_dir/environment/verify.py"
python3 -B "$source_dir/check_environment.py" --raw
mv activate.pending activate.sh
printf '\nIn each new Bash session, run\n  source %s/activate.sh\n' "$prefix"
