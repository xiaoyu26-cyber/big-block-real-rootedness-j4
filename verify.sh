#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
root=$PWD
if [[ -f SHA256SUMS ]]; then sha256sum --quiet -c SHA256SUMS; else echo "Missing release manifest" >&2; exit 2; fi
out=$(mktemp -d "${TMPDIR:-/tmp}/bigblocks-XXXXXXXX")
echo "Verification output: $out"
cd "$out"
cp -R "$root/checks" .
unset PYTHONOPTIMIZE
export LC_ALL=C PYTHONNOUSERSITE=1
python3 -c 'import sys, platform, scipy, mpmath, sympy; assert __debug__ and platform.machine()=="x86_64"; print(sys.version,scipy.__version__,mpmath.__version__,sympy.__version__)'
g++ --version | head -1
ulimit -c 0
gzip -dc "$root/data/roots.tsv.gz" > roots.tsv
gzip -dc "$root/data/radial.tsv.gz" > radial.tsv
g++ -std=c++17 -O2 checks/finite_short.cpp -lgmpxx -lgmp -o short
g++ -std=c++17 -O2 checks/finite_all_lengths.cpp -lgmpxx -lgmp -o full
gcc -std=c11 -O2 -fPIC -shared checks/interval_backend.c -l:libmpfi.so.0 -l:libmpfr.so.6 -lgmp -o checks/interval_backend.so
g++ -std=c++17 -O2 -ffp-contract=off checks/circle_binary.cpp -o binary
g++ -std=c++17 -O2 -ffp-contract=off checks/circle_mpfi.cpp checks/interval_backend.so -o mpfi
export PYTHONPATH="$out/checks"
python3 -c 'from mpfi_backend import lib; print("MPFI, MPFR, GMP",*[lib.versions(i).decode() for i in range(3)])'
run() { echo "Running $1"; local log="$1.log"; shift; "$@" > "$log" 2>&1 || { cat "$log"; return 1; }; tail -n 1 "$log"; }
run finite_short ./short 1250 roots.tsv
run finite_all_lengths ./full roots.tsv
run reject python3 checks/rejection.py ./short roots.tsv
run identities python3 checks/identities.py
run far_geometry python3 checks/far_geometry.py
run far_scalars python3 checks/far_scalars.py
for backend in mpmath mpfi; do
  export BIGBLOCKS_BACKEND=$backend
  for name in near chord seams middle endpoint; do
    run "${backend}_${name}" python3 "checks/${name}.py"
  done
done
run circle_binary ./binary
run circle_mpfi ./mpfi < radial.tsv
echo "PASS all proof stages"
