"""Rebuild signed acquisition margins from a pre-existing verified local cache."""
from decimal import Decimal
from pathlib import Path
import argparse
import csv
import hashlib
import json
import sys

BASE = Path(__file__).resolve().parents[2] / 'advance' / 'forest'
sys.path.insert(0, str(BASE))
from sources import files, records, names


def extract(cache, dst):
    for name, sha in files.items():
        with (cache / name).open('rb') as inp:
            assert hashlib.file_digest(inp, 'sha256').hexdigest() == sha
    results = []
    for task in names:
        plan = json.loads((BASE / 'frozen' / (task + '.json')).read_bytes())
        rows = records(cache, task)
        for group, m in enumerate(plan):
            i = set(m['flex'] or [0])
            f = set(m['forest'] or [0])
            if i == f:
                continue
            small, large = sorted((i, f), key=len)
            assert small < large
            y = [Decimal(str(rows[j][1])) for j in m['indices']]
            gap = max(y[j] for j in large-small) - max(y[j] for j in small)
            results.append([task, group, format(gap, 'f')])
    with dst.open('x', newline='') as h:
        w = csv.writer(h, lineterminator='\n')
        w.writerow(['task', 'group', 'signed_margin'])
        w.writerows(results)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--cache', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    extract(args.cache, args.out)
