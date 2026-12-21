#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE PYTHONPATH
export P="$PWD/local" BG="$PWD/bg" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
t=$(mktemp -d)
trap 'rm -f "$t/contract"; rmdir "$t"' EXIT
python3 action.py
python3 local/goal-312/root/characters.py
python3 checks/invariant_count.py
python3 checks/odd_count.py
python3 checks/compare.py
python3 checks/decompose.py
python3 checks/control.py
python3 checks/fr.py "$P"
python3 checks/check_fr.py
python3 checks/sanity.py
c++ -std=c++20 -O3 -ftrapv checks/contract.cpp -o "$t/contract"
python3 checks/mixed.py "$t/contract" both
python3 checks/metric.py
python3 checks/metric223.py "$P"
python3 -u checks/solve.py
python3 local/goal-254/schur.py 1009
python3 local/goal-254/schur.py 2017
python3 checks/ranks.py
