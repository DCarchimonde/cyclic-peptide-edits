#!/usr/bin/env bash
set -euo pipefail
g=synthesis/general
bash synthesis/advance/check.sh
for m in change bounds struct bio;do python -B "$g/$m/verify.py";done
python -B "$g/priority/verify.py" | diff "$g/priority/checks.json" -
python -B "$g/panel/verify.py" --post "$g/panel/post"
python -B "$g/independent/verify.py"
