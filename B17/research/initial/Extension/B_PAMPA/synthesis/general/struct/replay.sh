#!/usr/bin/env bash
# Run from B_PAMPA. First argument is the positions cache, second the transfer cache.
set -eu
a=synthesis/general/struct
mkdir -p runs
z=$(mktemp -d "$PWD/runs/conformers.XXXXXXXX")
echo "$z"
if [ "$#" -eq 2 ]; then
    cache=$1
    tc=$2
elif [ "$#" -eq 0 ]; then
    cache="$z/data"
    tc="$z/transfer"
    mkdir -p "$cache" "$tc"
    python -B - "$cache" "$tc" <<'PY'
import sys,urllib.request
from pathlib import Path
sys.path.insert(0, 'synthesis/general/struct')
from embed import files, P
from lock_site import url,sha
c,t=map(Path,sys.argv[1:])
P.load('esol',t,download=True)
for name,src,expected in [
    ('Datasets.xlsx','https://zenodo.org/api/records/19387552/files/Datasets.xlsx/content',files['Datasets.xlsx']),
    ('aq_orig.csv',url,sha)]:
    with urllib.request.urlopen(src,timeout=180) as r:
        (c/name).write_bytes(r.read())
    assert P.checksum(c/name)==expected
PY
else
    echo "Pass either no arguments or the two input cache directories." >&2
    exit 2
fi
python -B "$a/embed.py" --cache "$cache" --transfer "$tc" --out "$z" --jobs 2
python -B "$a/recommend.py" --cache "$cache" --transfer "$tc" --tmp "$z" --out "$z/frozen"
diff -qr "$a/frozen" "$z/frozen"
python -B "$a/assess.py" --cache "$cache" --transfer "$tc" --plans "$z/frozen" --out "$z/out"
diff -qr "$a/out" "$z/out"
python -B "$a/verify.py"
