"""Recompute the allocation diagnostics using only Python's standard library."""
import argparse
import csv
import hashlib
import io
import json
from fractions import Fraction as F
from math import isclose
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ADV = ROOT.parents[1] / 'advance'
C = ADV / 'calibration'
A = ADV / 'forest'
TASKS = ('site', 'logp', 'tb', 'tm', 'ri', 'syr')


def read(path, *keys):
    with path.open(newline='') as h:
        rows = list(csv.DictReader(h))
    result = {tuple(r[k] for k in keys): r for r in rows}
    assert len(rows) == len(result)
    return result


def close(x, y):
    assert isclose(float(x), float(y), abs_tol=5e-9, rel_tol=5e-9), (x, y)


def signed_lower(d, p, x):
    return sum(max(0, s-x) for s in d) - sum(max(0, s+x) for s in p)


def threshold(d, p):
    """First root at x=2r by exact piecewise-linear interpolation."""
    start = F(0)
    val = signed_lower(d, p, start)
    assert val > 0 and p
    knots = sorted({s for s in d if s > 0} | {-s for s in p if s < 0})
    for end in knots:
        nxt = signed_lower(d, p, end)
        if nxt <= 0:
            x = start + val*(end-start)/(val-nxt)
            assert signed_lower(d, p, x) == 0 and signed_lower(d, p, x/2) > 0
            return x/2
        start, val = end, nxt
    raise ValueError('No root found')


def risk(m, arm):
    roots = {0, *m[arm]}
    return F(sum(w for mask, w in m['cert'] if not any(mask & (1 << j) for j in roots)), 10**9)


def load(path, digest):
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == digest
    return json.loads(data)


def diagnostics():
    raw = read(A/'out/bygroup.csv', 'task', 'group', 'arm')
    cal = read(C/'out/instances.csv', 'task', 'group', 'arm')
    saved = read(A/'out/comparisons.csv', 'task', 'comparator')
    assert hashlib.sha256((ROOT/'margins.csv').read_bytes()).hexdigest() == 'dd3c24f45045f2dbf414ec7286cd93a6b5f492efd8257f66e7bb89bfdebb4b1f'
    margins = read(ROOT/'margins.csv', 'task', 'group')
    amap = json.loads((A/'frozen/manifest.json').read_text())['tasks']
    cmap = json.loads((C/'frozen/index.json').read_text())['tasks']
    totals = []
    for t in TASKS:
        main = load(A/'frozen'/(t+'.json'), amap[t]['hash'])
        swapped = load(C/'frozen'/(t+'.json'), cmap[t]['plan'])
        n = len(main)
        ids = [j for z in main for j in z['indices']]
        assert len(ids) == len(set(ids))
        d = []; p = []
        amount = received = open_reads = opened = order = count = 0
        donor = recovered = model_d = model_p = total = difference = 0
        for j, (m, h) in enumerate(zip(main, swapped, strict=True)):
            assert h['idx'] == m['indices']
            k = str(j)
            i, f = [set(m[x]) for x in ('flex', 'forest')]
            assert i == set(h['flex']) and f == set(h['forest'])
            assert len(h['flex_counts']) == len(i) and len(h['forest_counts']) == len(f)
            for a, b in [('flex', 'forest_counts'), ('forest', 'flex_counts')]:
                u, v = set(h[a]), set(h[b])
                assert u <= v or v <= u
            y = {}
            for arm in ('flex', 'forest', 'flex_counts', 'forest_counts'):
                z = cal[t, k, arm]
                y[arm] = F(z['loss'])
                assert int(z['reads']) == len(h[arm])
                if arm in ('flex', 'forest'):
                    r = raw[t, k, arm]
                    assert int(z['reads']) == int(r['reads'])
                    close(y[arm], r['loss'])
                    close(risk(m, arm), r['bound'])
            total += len(i)
            delta = y['forest'] - y['flex']
            difference += delta
            change = risk(m, 'forest') - risk(m, 'flex')
            count += (y['forest_counts']-y['flex']+y['forest']-y['flex_counts'])/2
            order += (y['flex_counts']-y['flex']+y['forest']-y['forest_counts'])/2
            if len(i) == len(f):
                assert i == f and delta == change == 0
                continue
            s = F(margins.pop((t, k))['signed_margin'])
            if len(i) > len(f):
                assert not f and 0 in i
                donor += delta
                amount += len(i)
                model_d += change
                d.append(s)
                if t not in ('tb', 'tm'):
                    close(max(0, s), delta)
            else:
                assert i < f and 0 in f
                recovered -= delta
                received += len(f)-len(i)
                model_p -= change
                p.append(s)
                if not i:
                    opened += 1
                    open_reads += len(f)
                if t not in ('tb', 'tm'):
                    close(max(0, s), -delta)
        assert count+order == difference == donor-recovered
        assert amount == received and total == 2*n
        within = signed_lower(d, p, 0)/n
        close(difference/n, saved[t, 'flex']['delta'])
        close(within, saved[(t+'_within' if t in ('tb','tm') else t), 'flex']['delta'])
        assert 0 < recovered < donor and 0 < model_d < model_p
        radius = threshold(d,p)
        totals.append(dict(task=t, groups=n, dropped=len(d), expanded=len(p)-opened, newly_opened=opened,
            moved=amount, to_new=open_reads, lost_per_read=donor/amount, recovered_per_read=recovered/amount,
            adverse_lost_per_read=model_d/amount, adverse_recovered_per_read=model_p/amount,
            recovered_fraction=recovered/donor, adverse_fraction=model_p/model_d,
            observed_gap=difference/n, risk_gap=(model_d-model_p)/n, count_term=count/n, order_term=order/n,
            count_fraction=count/difference, same_table_gap=within, evaluation_shift=difference/n-within,
            same_table_radius=radius, radius_fraction=str(radius)))
    assert not margins
    return totals


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    rows = diagnostics()
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator='\n')
    writer.writeheader()
    for row in rows:
        writer.writerow({k: format(float(v), '.11g') if isinstance(v, F) else v for k, v in row.items()})
    if args.out:
        with args.out.open('xb') as h:
            h.write(buf.getvalue().encode())
    else:
        assert buf.getvalue().encode() == (ROOT/'summary.csv').read_bytes()
    print('PASS nested schedules, decompositions and exact radii', {k: sum(z[k] for z in rows)
          for k in ('groups','dropped','expanded','newly_opened','moved','to_new')})
