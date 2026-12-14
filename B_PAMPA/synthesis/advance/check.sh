#!/usr/bin/env bash
# Run from B_PAMPA. Checked-in tables and hashes only.
set -eu
python -B synthesis/verify_all.py --upstream
a=synthesis/advance
python -B "$a/verify.py"
python -B "$a/peptide/verify.py"
python -B "$a/overlap/verify.py" --inventory
python -B "$a/fair/verify.py"
python -B "$a/price/verify.py"
