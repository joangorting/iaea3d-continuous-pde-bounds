#!/bin/bash
# Independent numerical cross-check only. Run locally on Linux x86-64.
set -euo pipefail
cd "$(dirname "$0")/.."
test "$(uname -sm)" = "Linux x86_64"
export LC_ALL=C OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} OPENBLAS_NUM_THREADS=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -B audit/guard.py manifest
for v in A B; do
  d=a
  if test "$v" = B; then d=b; fi
  flags=(-DNDEBUG -ffp-contract=off -ftrapv -std=c++20 -O3 -pthread)
  clang++ "${flags[@]}" "$d/index.cpp" -lcrypto -o "$tmp/i"
  clang++ "${flags[@]}" "$d/residual.cpp" -o "$tmp/r"
  clang++ "${flags[@]}" "$d/cross.cpp" -o "$tmp/c"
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
  /usr/bin/time -v "$tmp/c" 16 >"$tmp/${v}cross.16"
  cmp "$tmp/${v}cross.16" "records/${v}cross.16"
done
python3 -B - "$tmp/Across.16" "$tmp/Bcross.16" <<'PY'
from fractions import Fraction
from pathlib import Path
import sys
from flint import arb, ctx, fmpq

ctx.prec = 256
n = 16
a_cat = {(4, 4): [Fraction(0)] * 3, (4, 5): [Fraction(0)] * 3, (5, 5): [Fraction(0)] * 3}
a_arb = [arb(0), arb(0), arb(0)]
for line in Path(sys.argv[1]).read_text().splitlines():
    if not line.startswith("row "):
        continue
    _, z, kind, w, *vals = line.split()
    z, kind, w = int(z), int(kind), int(w)
    area = Fraction(200 if kind == 4 else 100, n * n)
    den = 36 * 36 * (1 << 72) * w
    area_b = arb(200 if kind == 4 else 100) / (n * n)
    den_b = arb(36 * 36) * (arb(1 << 36) ** 2) * arb(w)
    for j, v in enumerate(vals):
        iv = int(v)
        a_cat[(z, kind)][j] += area * Fraction(iv, den)
        a_arb[j] += area_b * arb(iv) / den_b

b_cat = {(4, 4): [Fraction(0)] * 3, (4, 5): [Fraction(0)] * 3, (5, 5): [Fraction(0)] * 3}
b_arb = [arb(0), arb(0), arb(0)]
for line in Path(sys.argv[2]).read_text().splitlines():
    if not line.startswith("row "):
        continue
    _, z, kind, *vals = line.split()
    z, kind = int(z), int(kind)
    area = Fraction(200 if kind == 4 else 100, n * n)
    den = 900 * (1 << 72)
    area_b = arb(200 if kind == 4 else 100) / (n * n)
    den_b = arb(900) * (arb(1 << 36) ** 2)
    for j, v in enumerate(vals):
        iv = int(v)
        b_cat[(z, kind)][j] += area * Fraction(iv, den)
        b_arb[j] += area_b * arb(iv) / den_b

if a_cat != b_cat:
    raise SystemExit("exact cross-law category mismatch")
a_tot = [sum((a_cat[k][j] for k in a_cat), Fraction(0)) for j in range(3)]
b_tot = [sum((b_cat[k][j] for k in b_cat), Fraction(0)) for j in range(3)]
if a_tot != b_tot:
    raise SystemExit("exact cross-law total mismatch")
for j in range(3):
    q = fmpq(a_tot[j].numerator, a_tot[j].denominator)
    if not (a_arb[j].overlaps(b_arb[j]) and a_arb[j].contains(q) and b_arb[j].contains(q)):
        raise SystemExit("cross-law Arb containment mismatch")
print("PASS exact A = B cross-law rational equality and 256-bit Arb containment")
PY
python3 -O -B a/endpoint.py "$tmp" | cmp - bounds.tsv
python3 -O -B b/balls.py "$tmp" | cmp - bounds.tsv
python3 -B audit/guard.py manifest
