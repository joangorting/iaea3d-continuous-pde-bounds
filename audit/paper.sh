#!/bin/bash
set -euo pipefail
root=$PWD
export TZ=UTC SOURCE_DATE_EPOCH=1700000000
tectonic --version | grep -Fx 'Tectonic 0.17.0'
for i in 1 2; do
 dir="$1/doc$i"
 mkdir "$dir"
 cp paper/main.tex "$dir/"
 (
 cd "$dir"
 tectonic -C --keep-logs main.tex > transcript 2>&1 || { cat transcript; exit 1; }
 if grep -Ei 'warning:|latex warning|package .*warning|overfull|underfull|bad box|^!' main.log transcript; then exit 1; fi
 grep -F '(7 pages,' main.log
 cmp "$root/paper/main.pdf" main.pdf
 )
done
cmp "$1/doc1/main.pdf" "$1/doc2/main.pdf"
swift audit/pdf.swift "$1/doc1/main.pdf"
