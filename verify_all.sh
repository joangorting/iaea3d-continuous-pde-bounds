#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export LC_ALL=C TZ=UTC SOURCE_DATE_EPOCH=1798675200 PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
unset PYTHONHOME PYTHONPATH LEAN_PATH LEAN_SRC_PATH
export PATH="${LEAN_BIN:-$HOME/.elan/toolchains/leanprover--lean4---v4.36.0/bin}:${IAEA_DEPS:-$HOME/venvs/iaea3d}/bin:$PATH"
scratch=$(mktemp -d "${TMPDIR:-/tmp}/iaea3d.XXXXXXXX")
trap 'chmod -R u+w "$scratch" 2>/dev/null || true; rm -rf "$scratch"' EXIT
echo '[1/6] Inventory, witness chunks and dependencies'
python3 -B audit/guard.py manifest
cp MANIFEST.sha256 "$scratch/original"
python3 -B - <<'PY'
from importlib.metadata import version
import sys
if sys.byteorder!='little':raise SystemExit('little-endian host required')
for row in open('requirements.txt'):
 name,pin=row.strip().split('==')
 if version(name)!=pin:raise SystemExit('version mismatch '+name)
PY
echo '[2/6] Lean 4.36, fresh kernel, nanoda and verified con-ron'
bash audit/kernels.sh "$scratch"
echo '[3/6] Build, check printed bounds, run negative controls'
flags=(-std=c++20 -pthread -DNDEBUG -ffp-contract=off -O3)
safe=(-fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer)
export ASAN_OPTIONS=halt_on_error=1:quarantine_size_mb=16:detect_leaks=0 UBSAN_OPTIONS=halt_on_error=1
for prog in index residual cross; do
 suffix=idx
 if test "$prog" = residual; then suffix=res; fi
 if test "$prog" = cross; then suffix=cross; fi
 clang++ "${flags[@]}" -ftrapv "a/$prog.cpp" -o "$scratch/A.$suffix"
 clang++ "${flags[@]}" "${safe[@]}" "a/$prog.cpp" -o "$scratch/S.$suffix"
 clang++ "${flags[@]}" -ftrapv "b/$prog.cpp" -o "$scratch/B.$suffix"
done
clang++ "${flags[@]}" -ftrapv audit/fault.cpp -o "$scratch/fault"
for mode in normal optimized; do
 opts=(-B)
 if test "$mode" = optimized; then opts=(-O -B); fi
 python3 "${opts[@]}" audit/check_paper_bounds.py
 python3 "${opts[@]}" audit/tamper.py "$scratch"
done
echo '[4/6] Two cached builds and PDF text audit'
bash audit/paper.sh "$scratch"
echo '[5/6] Recompute reserved-energy forms, inertia counts, residuals and cross-law traces'
run_check() {
 local name=$1
 shift
 echo "START $name"
 /usr/bin/time -l "$@" >"$scratch/$name" 2>"$scratch/timing" || { cat "$scratch/timing"; exit 1; }
 awk '/ real / || /maximum resident set size/ {print}' "$scratch/timing"
}
for g in 4692 5000; do
 for v in A B; do
  dir=a
  if test "$v" = B; then dir=b; fi
  python3 -O -B "$dir/matrix.py" "$g" "$scratch/$v$g.mat"
  cmp "records/$v$g.mat" "$scratch/$v$g.mat"
 done
 for v in A B S; do
  law=$v
  if test "$v" = S; then law=A; fi
  run_check "$v$g.idx" "$scratch/$v.idx" "$g" "$scratch/$law$g.mat"
  cmp "records/$law$g.idx" "$scratch/$v$g.idx"
  cat "$scratch/$v$g.idx"
  for n in 8 16; do
   run_check "$v$g.$n" "$scratch/$v.res" "$n" "$g"
   cmp "records/$law$g.$n" "$scratch/$v$g.$n"
   head -2 "$scratch/$v$g.$n"
  done
 done
 for n in 8 16; do
  tail -n +2 "$scratch/A$g.$n" >"$scratch/first"
  tail -n +2 "$scratch/B$g.$n" >"$scratch/second"
  cmp "$scratch/first" "$scratch/second"
 done
done
for v in A B S; do
 law=$v
 if test "$v" = S; then law=A; fi
 run_check "${v}cross.16" "$scratch/$v.cross" 16
 cmp "records/${law}cross.16" "$scratch/${v}cross.16"
 head -2 "$scratch/${v}cross.16"
done
python3 -B - "$scratch/Across.16" "$scratch/Bcross.16" <<'PY'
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
for opt in normal optimized; do
 flags=(-B)
 if test "$opt" = optimized; then flags=(-O -B); fi
 python3 "${flags[@]}" a/endpoint.py "$scratch" >"$scratch/exact"
 python3 "${flags[@]}" b/balls.py "$scratch" >"$scratch/arb"
 cmp "$scratch/exact" "$scratch/arb"
 cmp bounds.tsv "$scratch/arb"
done
cat "$scratch/exact"
echo '[6/6] Repeat inventory and manifest comparison'
cmp MANIFEST.sha256 "$scratch/original"
python3 -B audit/guard.py manifest
echo 'PASS iaea3d-continuous-pde-bounds v2.0.0'
