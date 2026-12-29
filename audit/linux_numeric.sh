#!/bin/bash
# Independent numerical cross-check only. Run locally on Linux x86-64.
set -euo pipefail
cd "$(dirname "$0")/.."
test "$(uname -sm)" = "Linux x86_64"
export LC_ALL=C OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -B audit/guard.py manifest
for v in A B; do
  d=a
  if test "$v" = B; then d=b; fi
  flags=(-DNDEBUG -ffp-contract=off -ftrapv -std=c++20 -O3 -pthread)
  clang++ "${flags[@]}" "$d/index.cpp" -lcrypto -o "$tmp/i"
  clang++ "${flags[@]}" "$d/residual.cpp" -o "$tmp/r"
  for g in 4692 5000; do
    python3 -O -B "$d/matrix.py" "$g" "$tmp/$v$g.mat"
    cmp "$tmp/$v$g.mat" "records/$v$g.mat"
    /usr/bin/time -v "$tmp/i" "$g" "$tmp/$v$g.mat" >"$tmp/$v$g.idx"
    cmp "$tmp/$v$g.idx" "records/$v$g.idx"
    for n in 8 16; do
      /usr/bin/time -v "$tmp/r" "$n" "$g" >"$tmp/$v$g.$n"
      cmp "$tmp/$v$g.$n" "records/$v$g.$n"
    done
  done
done
python3 -O -B a/endpoint.py "$tmp" | cmp - bounds.tsv
python3 -O -B b/balls.py "$tmp" | cmp - bounds.tsv
python3 -B audit/guard.py manifest
