#!/bin/sh
# Run from any directory with the released tree intact.
set -eu
cd "$(dirname "$0")"
case "${1:-quick}" in
  quick|full) ;;
  *) echo "Usage: sh check.sh [quick|full]" >&2; exit 2 ;;
esac
export LC_ALL=C LEAN_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONUTF8=1 PYTHONOPTIMIZE=0
base=$(mktemp -d "${TMPDIR:-/tmp}/quartic.XXXXXXXX")
trap 'rm -rf "$base"' EXIT
trap 'exit 1' HUP INT TERM
export TMPDIR="$base" CLANG_MODULE_CACHE_PATH="$base/modules"
compiler="${CXX:-c++}"
lean --version | grep -F 'version 4.24.0' >/dev/null
for proof in Ports Collapse Endpoint; do
    lean -j1 "proofs/$proof.lean"
done >"$base/axioms.txt"
diff -u checks/axioms.txt "$base/axioms.txt"
cat "$base/axioms.txt"

python3 -B code/boundary.py >"$base/boundary.inc" 2>"$base/quick.txt"
{
    python3 -B code/raw.py "$base/boundary.inc"
    python3 -B code/controls.py "$base/boundary.inc"
    python3 -B code/verify_forms.py
    python3 -B code/verify_parallel.py
    python3 -B code/verify_multiplicity.py
    "$compiler" -std=c++17 -O3 code/verify_pairs.cpp -o "$base/pairs"
    for n in 6 7 8 9 10; do "$base/pairs" 2 "$n"; done
    for n in 9 10 11; do "$base/pairs" 3 "$n"; done
    "$base/pairs" 4 12
} >>"$base/quick.txt"
diff -u checks/quick.txt "$base/quick.txt"
cat "$base/quick.txt"
if [ "${1:-quick}" = quick ]; then exit 0; fi

python3 -B code/orbits.py >"$base/centre.txt"
for n in 9 10 11; do
    "$compiler" -std=c++17 -O3 "-I$base" "-DCENTRE=$n" code/centre.cpp -o "$base/centre"
    "$base/centre" 0 2>>"$base/centre.txt"
    if [ "$n" -ge 10 ]; then "$base/centre" 1 2>>"$base/centre.txt"; fi
    if [ "$n" = 11 ]; then
        "$base/centre" 2 2>>"$base/centre.txt"
        "$base/centre" 3 --replay >"$base/residual.txt" 2>>"$base/centre.txt"
    fi
done
diff -u checks/residual.txt "$base/residual.txt"
cat "$base/centre.txt"
echo 'Checking every joint case with a second basis and forest enumeration'
python3 -B code/replay.py <"$base/residual.txt" >"$base/joint.txt"
cat "$base/joint.txt" >>"$base/centre.txt"
diff -u checks/centre.txt "$base/centre.txt"
cat "$base/joint.txt"
