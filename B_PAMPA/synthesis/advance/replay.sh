#!/usr/bin/env bash
# Recompute S16–S18 and S23–S24. Requires public inputs and the reference environment.
set -eu
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p runs
z=$(mktemp -d "$PWD/runs/advance.XXXXXXXX")
echo "$z"
a=synthesis/advance
cache="$z/data"
tc="$z/transfer_data"
rc="$z/rt_data"
if [ "$#" -eq 3 ]; then
    cache=$(realpath "$1")
    tc=$(realpath "$2")
    rc=$(realpath "$3")
elif [ "$#" -eq 0 ]; then
    (cd synthesis/transfer && python -B verify.py --download --cache "$tc")
    python -B synthesis/retention/lock.py --cache "$rc" --out "$z/rt_plans"
    diff -qr synthesis/retention/frozen "$z/rt_plans"
else
    echo 'Supply no arguments or the three existing caches (source, transfer, retention).' >&2
    exit 2
fi
python -B "$a/forest/lock.py" --cache "$cache" --out "$z/f"
diff -qr "$a/forest/frozen" "$z/f"
python -B "$a/forest/evaluate.py" --cache "$cache" --plans "$z/f" --retention "$rc" --transfer "$tc" --out "$z/fout"
python -B "$a/forest/historical.py" --retention "$rc" --transfer "$tc" --out "$z/fout"
python -B "$a/forest/validate.py" > "$z/fout/validation.json"
diff -qr "$a/forest/out" "$z/fout"
python -B "$a/forest/identity_audit.py" --cache "$cache" --out "$z/identity.json"
diff "$a/forest/identity.json" "$z/identity.json"
python -B "$a/calibration/fit.py" --cache "$cache" --out "$z/c"
diff -qr "$a/calibration/frozen" "$z/c"
python -B "$a/calibration/assess.py" --cache "$cache" --retention "$rc" --transfer "$tc" --plans "$z/c" --out "$z/cout"
diff -qr "$a/calibration/out" "$z/cout"
python -B "$a/positions/lock_site.py" --cache "$cache" --transfer "$tc" --out "$z/p"
diff -qr "$a/positions/frozen" "$z/p"
python -B "$a/positions/score_site.py" --cache "$cache" --retention "$rc" --transfer "$tc" --plans "$z/p" --out "$z/pout"
diff -qr "$a/positions/out" "$z/pout"
python -B "$a/positions/bridge.py" --cache "$cache" --transfer "$tc" --out "$z/bridge"
python -B "$a/positions/decompose.py" --folder "$z/bridge"
diff -qr "$a/positions/bridge" "$z/bridge"
echo 'PASS all regenerated plans, results, identity checks and mixture comparisons.'
