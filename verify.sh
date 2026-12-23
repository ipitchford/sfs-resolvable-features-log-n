#!/bin/bash
# verify.sh quick|full|big|exact400 -- reproduce every number in the paper.
#   quick    : verify.py (26 checks, ~10 s, 0.7 GB)
#   full     : quick + exact-vs-float validation n=10..200 + counts n=10..1600
#              + Part 1 sums n=10,100,1000 + plain-guide table (~3 min, < 1 GB)
#   big      : counts at n=3200, 6400 (~3 min, ~2.5 GB)
#   exact400 : exact mpmath evaluation of the definition at n=400 (~40 min, single thread)
# Needs python3 with numpy, scipy, mpmath, numba (set PYTHON=... to choose the interpreter).
set -euo pipefail
cd "$(dirname "$0")"
PY="${PYTHON:-python3}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
mode="${1:-quick}"
mkdir -p out
rc=0
run() { # name expected cmd...
  local name="$1" exp="$2"; shift 2
  echo "== $name"; "$@" > "out/$name.txt"
  "$PY" compare.py "out/$name.txt" "expected/$exp" || rc=1
}
quick() { run verify verify.txt "$PY" -O verify.py; }
case "$mode" in
  quick) quick ;;
  full)
    quick
    (cd scripts && "$PY" validate_exact.py 10 20 40 80 160 200) > out/validate_exact_10_200.txt
    "$PY" compare.py out/validate_exact_10_200.txt expected/validate_exact_10_200.txt || rc=1
    (cd scripts && "$PY" counts.py 10 20 40 80 160 200 400 800 1600) > out/counts_10_1600.txt
    "$PY" compare.py out/counts_10_1600.txt expected/counts_10_1600.txt || rc=1
    (cd scripts && "$PY" part1_sum.py 10 100 1000) > out/part1_10_1000.txt
    "$PY" compare.py out/part1_10_1000.txt expected/part1_10_1000.txt || rc=1
    (cd scripts && "$PY" plain_guide.py) > out/plain_guide.txt
    "$PY" compare.py out/plain_guide.txt expected/plain_guide.txt || rc=1 ;;
  big)
    (cd scripts && "$PY" counts.py 3200 6400) > out/counts_3200_6400.txt
    "$PY" compare.py out/counts_3200_6400.txt expected/counts_3200_6400.txt || rc=1 ;;
  exact400)
    (cd scripts && "$PY" validate_exact.py 400) > out/validate_exact_400.txt
    "$PY" compare.py out/validate_exact_400.txt expected/validate_exact_400.txt || rc=1 ;;
  *) echo "usage: $0 quick|full|big|exact400"; exit 2 ;;
esac
[ $rc -eq 0 ] && echo "VERIFY $mode: ALL MATCH" || echo "VERIFY $mode: DIFFERENCES FOUND"
exit $rc
