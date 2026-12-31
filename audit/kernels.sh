#!/bin/bash
set -euo pipefail
root=$PWD
cp -R lean "$1/lean"
chmod -R u+w "$1/lean"
cd "$1/lean"
python3 -B "$root/audit/guard.py" pins
lake --wfail build
lake env leanchecker --fresh Enclosure
names=$(awk '/^theorem /{print "Enclosure."$2}' Enclosure.lean)
lake env leanexport Enclosure -- $names >core.ndjson
python3 -B "$root/audit/guard.py" export
nanoda_bin nanoda.json
con-ron --verified --jobs=2 core.ndjson
python3 -B "$root/audit/guard.py" pins
