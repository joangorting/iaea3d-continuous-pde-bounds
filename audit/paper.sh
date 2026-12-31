#!/bin/bash
set -euo pipefail
root=$PWD
export TZ=UTC SOURCE_DATE_EPOCH=1798675200
tectonic --version | grep -Fx 'Tectonic 0.17.0'
for i in 1 2; do
 dir="$1/doc$i"
 mkdir "$dir"
 cp paper/main.tex "$dir/"
 chmod u+w "$dir/main.tex"
 (
 cd "$dir"
 tectonic -C --keep-logs main.tex > transcript 2>&1 || { cat transcript; exit 1; }
 if grep -Ei 'warning:|latex warning|package .*warning|overfull|underfull|bad box|^!' main.log transcript; then exit 1; fi
 grep -F '(7 pages,' main.log
 cmp "$root/paper/main.pdf" main.pdf
 )
done
cmp "$1/doc1/main.pdf" "$1/doc2/main.pdf"
checked=0
if [ "$(uname -s)" = "Darwin" ] && command -v swift >/dev/null 2>&1; then
 swift audit/pdf.swift "$1/doc1/main.pdf"
 checked=1
fi
if command -v pdftotext >/dev/null 2>&1; then
 pdftotext -layout "$1/doc1/main.pdf" "$1/doc1/layout.txt"
 python3 -B - "$1/doc1/layout.txt" <<'PY'
import sys
from pathlib import Path
raw = Path(sys.argv[1]).read_bytes()
bad = [(i, hex(c)) for i, c in enumerate(raw) if c < 32 and c not in (9, 10, 12, 13)]
if bad:
    raise SystemExit("pdftotext C0 control chars: " + repr(bad[:8]))
words = "".join(raw.decode("utf-8").split())
for phrase in [
    "AuthorandAI-UseDisclosure.", "AndersHoulberg", "0009-0001-5943-3957", "anders@ainders.dk",
    "1.0290641700", "1.0290843479", "1.0290598173", "1.0290801965",
    "0.1517073", "1.517073", "0.15pcm", "4186884278", "147636636947",
]:
    if phrase not in words:
        raise SystemExit("pdftotext missing " + phrase)
print("PASS pdftotext -layout disclosure, identity, fine bounds, shift and 0 C0 control chars")
PY
 checked=1
fi
test "$checked" -eq 1
