#!/usr/bin/env bash
# Run every check of the repository. Requires Python 3.10+ with numpy, networkx and python-igraph; g++ with OpenMP for
# the optional profile computation (set PROFILES=1). Set PY to the interpreter (default: python3).
set -euo pipefail
PY=${PY:-python3}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
here=$(cd "$(dirname "$0")" && pwd); cd "$here"
echo "== checksums"
sha256sum -c --quiet SHA256SUMS || { echo "REPOSITORY CHECKSUMS FAILED"; exit 1; }; echo "repository checksums OK"
(cd construct/srg1053_526_20261227 && sha256sum -c --quiet SHA256SUMS) || { echo "PACKAGE CHECKSUMS FAILED"; exit 1; }; echo "original package checksums OK"
echo "== original package verifier"
(cd construct/srg1053_526_20261227 && "$PY" -B verify.py | diff -q verify.txt - > /dev/null) && echo "package verify.py reproduces verify.txt"
if [ "${PROFILES:-0}" = 1 ]; then
  echo "== original package profile computation (Theorem 1.2)"
  tmp=$(mktemp -d); cp -r construct/srg1053_526_20261227/. "$tmp"/
  (cd "$tmp" && g++ -O3 -std=c++17 -fopenmp descendants.cpp -o descendants && ./descendants | diff -q descendants.txt - > /dev/null) \
    && echo "descendants.cpp reproduces descendants.txt"; rm -rf "$tmp"
fi
echo "== figures"
tmp=$(mktemp -d); cp note/figures/*.tikz "$tmp"/
(cd note/figures && "$PY" -B make_fig.py > /dev/null)
for f in note/figures/*.tikz; do cmp -s "$f" "$tmp/$(basename "$f")" || { echo "figure $f differs"; exit 1; }; done
rm -rf "$tmp"; echo "figures reproduced from the construction data"
cd verify
for s in check_graphs.py rebuild.py transversal.py example117.py other_orders.py descendants_sample.py descendants_cert.py; do
  echo "== $s"; "$PY" -B "$s" > "${s%.py}.out" 2>&1; cat "${s%.py}.out"
done
grep -q False *.out && { echo "SOME CHECK FAILED"; exit 1; }
echo "ALL CHECKS PASS"
