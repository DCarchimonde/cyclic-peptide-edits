"""Outcome-informed upper bound for monotone shrinkage of archived calendar choices.

Run from B_PAMPA. By default only the four published CSVs and SciPy are needed.
Use --check-raw to verify all score partitions from a second kernel calculation.
"""
from argparse import ArgumentParser
from collections import defaultdict
from csv import DictReader, DictWriter
from decimal import Decimal as D
from fractions import Fraction as F
from pathlib import Path

from scipy.optimize import linprog

YEARS = (2020, 2021, 2023)
SCORES = ('margin', 'projection', 'bias')
CAL = Path('results/multicentre/calendar')
FRONTIER = Path('results/frontier')


def read(path):
    with path.open(newline='', encoding='utf-8') as f:
        yield from DictReader(f)


def save(path, rows):
    with path.open('w', newline='', encoding='utf-8') as f:
        writer = DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def key(row):
    return int(row.get('end', row.get('cutoff'))), row['group_id'], int(row['cost'])


def archive():
    # All exact arithmetic here refers to the archived decimal fields.
    probs = defaultdict(list)
    for row in read(FRONTIER/'transfer/probabilities.csv'):
        if (row['experiment'], row['policy'], row['view']) == ('calendar', 'leading', 'fingerprint'):
            probs[key(row)].append(D(row['probability']))
    panels = {}
    for row in read(CAL/'panels.csv'):
        if (row['field'], row['policy']) == ('archive', 'leading'):
            assert key(row) not in panels
            panels[key(row)] = row
    rows = {}
    for r in read(FRONTIER/'margins/calendar_margins.csv'):
        if r['policy'] != 'leading':
            continue
        k = key(r)
        assert k not in rows and len(probs[k]) == 2 and sum(probs[k]) == 1
        x, y = probs[k]
        h, gap, signed = F(r['hit']), F(r['gap']), D(r['margin'])
        assert h == (F(1, 2) if abs(signed) <= D('1e-7') else int(signed > 0))
        p = panels[k]
        assert F(p['hit']) == h and F(p['regret']) == (1-h)*gap
        hierarchy = (k[0], p['cluster'], p['source'], p['backbone'], k[1], k[2])
        rows[k] = dict(hierarchy=hierarchy, signed=signed, gap=gap, hit=h,
                       margin=abs(signed), projection=D(r['pair_fraction']), bias=abs(x-y))
    assert len(rows) == 80 and rows.keys() == panels.keys() == probs.keys()
    assert sum(r['hit'] == F(1, 2) for r in rows.values()) == 1
    # Equal weights per child of each hierarchy node, down to the budget.
    children = defaultdict(set)
    for row in rows.values():
        z = row['hierarchy']
        for i in range(1, len(z)):
            children[z[:i]].add(z[i])
    assert {k[0] for k in rows} == set(YEARS)
    assert all(s == set(range(2, 17, 2)) for prefix, s in children.items() if len(prefix) == 5)
    for r in rows.values():
        z = r['hierarchy']
        weight = F(1)
        for i in range(1, len(z)):
            weight /= len(children[z[:i]])
        r.update(weight=weight, gain=weight*r['gap']*(r['hit'] - F(1, 2)))
    baseline = {}
    for t in read(CAL/'estimates.csv'):
        if t['field'] == 'archive' and t['policy'] in ('leading', 'uniform'):
            baseline[int(t['end']), t['policy']] = F(t['regret'])
    for year in YEARS:
        group = [r for k, r in rows.items() if k[0] == year]
        assert sum(r['weight'] for r in group) == 1
        assert sum(r['weight']*r['gap']/2 for r in group) == baseline[year, 'uniform']
        assert sum(r['gain'] for r in group) == baseline[year, 'uniform'] - baseline[year, 'leading']
    return rows, [baseline[y, 'uniform'] for y in YEARS]


def steps(rows):
    # A tied hard decision always gives uniform loss. It cannot constrain
    # monotonicity at the other scores because it can take any intermediate value.
    active = [(k, r) for k, r in rows.items() if r['gain'] != 0]
    arms = [('uniform', D(0), (F(0),)*3)]
    for s in SCORES:
        levels = sorted(set(r[s] for k, r in active))
        assert levels[0] > 0 and levels[-1] <= 1
        for left, right in zip([D(0)] + levels[:-1], levels, strict=True):
            threshold = (left + right)/2
            gains = tuple(sum((r['gain'] for k, r in active
                               if k[0] == yr and r[s] >= threshold), F(0)) for yr in YEARS)
            arms.append((s, threshold, gains))
    return arms


def check_raw(rows, arms):
    import numpy as np
    from rdkit import rdBase
    from threadpoolctl import threadpool_limits
    from check_calendar import inputs
    with rdBase.BlockLogs(), threadpool_limits(1):
        inv, K, y = inputs()
        position = {k: i for i, k in enumerate(inv)}
        menus = defaultdict(list)
        for i, r in enumerate(inv.values()):
            menus[r['group_id']].append(i)
        orders = defaultdict(list)
        for r in read(CAL/'orders.csv'):
            if r['policy'] == 'leading':
                orders[int(r['end']), int(r['cost'])].append((position[r['left']], position[r['right']]))
        aliases = {s: defaultdict(set) for s in SCORES}
        eye = np.eye(len(K))
        for (yr, menu, cost), row in rows.items():
            a, b = menus[menu]
            v = (eye[a]-eye[b])*np.sign(y[0, a]-y[0, b])
            i, j = np.array(orders[yr, cost]).T
            A = eye[i]-eye[j]
            assert 2*len(i) == cost
            G = A@K@A.T + .25*np.eye(len(i))
            dy, d = A@y[0], A@K@v
            w = np.linalg.solve(G, dy)
            m, norm2 = d@w, v@K@v
            explained = d@np.linalg.solve(G, d)
            t = np.sqrt((norm2-explained)*(dy@w))
            bias = (m/(np.hypot(m, t)+t))**2
            observed = dict(margin=abs(m), projection=explained/norm2, bias=bias)
            np.testing.assert_allclose([m, v@y[0], *observed.values()],
                                       [float(row['signed']), float(row['gap']),
                                        *[float(row[s]) for s in SCORES]], rtol=0, atol=1.e-12)
            if row['gain'] != 0:
                signature = (menu, tuple(sorted(orders[yr, cost])))
                for s in SCORES:
                    aliases[s][row[s]].add(signature)
                for s, threshold, _ in arms[1:]:
                    assert (observed[s] >= float(threshold)) == (row[s] >= threshold)
        # Equal archived scores always describe the same query and reference set.
        assert all(len(ids) == 1 for by_score in aliases.values() for ids in by_score.values())
    print('Independent reconstruction reproduced every cutoff partition.')


def solve(name, arms, baseline):
    # The game has three columns (years) and one row per pure threshold.
    a = [arm for arm in arms if arm[0] in ('uniform', name) or name == 'hull']
    G = [arm[2] for arm in a]
    M = [list(map(float, row)) for row in G]
    n = len(a)
    # Primal: maximize t subject to G^T p >= t. Dual: minimize z with G q <= z.
    primal = linprog([0]*n+[-1], A_ub=[[-x for x in col]+[1] for col in zip(*M)],
                     b_ub=[0]*3, A_eq=[[1]*n+[0]], b_eq=[1], bounds=[(0, None)]*n+[(None, None)])
    dual = linprog([0]*3+[1], A_ub=[row+[-1] for row in M], b_ub=[0]*n,
                   A_eq=[[1]*3+[0]], b_eq=[1], bounds=[(0, None)]*3+[(None, None)])
    assert primal.success and dual.success
    def simplex(solution):
        weights = [F(float(x)).limit_denominator(10**6) for x in solution.x[:-1]]
        assert sum(weights) == 1 and min(weights) >= 0
        return weights
    p, q = simplex(primal), simplex(dual)
    # Prefer the smallest threshold in the case of multiple optimal pure rules.
    dot = lambda u, v: sum(x*y for x, y in zip(u, v, strict=True))
    upper = max(dot(row, q) for row in G)
    assert min(dot(p, col) for col in zip(*G)) == upper
    for i, g in enumerate(G):
        if min(g) == upper:
            p = [F(j == i) for j in range(n)]
            break
    gain = [dot(p, col) for col in zip(*G)]
    assert min(gain) == upper
    assert abs(float(upper) + primal.fun) < 1.e-11 and abs(float(upper) - dual.fun) < 1.e-11
    summary = dict(family=name, steps=n-1, best_single_step=float(max(map(min, G))),
                   maximin_exact=str(upper), maximin_gain=float(upper))
    for i, yr in enumerate(YEARS):
        summary['dual_'+str(yr)] = str(q[i])
        summary['gain_'+str(yr)] = float(gain[i])
        summary['loss_'+str(yr)] = float(baseline[i]-gain[i])
    mixture = [dict(family=name, score=s, threshold=str(t), mass_exact=str(w), mass=float(w))
               for w, (s, t, _) in zip(p, a, strict=True) if w]
    return summary, mixture


def run(out, raw):
    rows, baseline = archive()
    arms = steps(rows)
    if raw:
        check_raw(rows, arms)
    results, mixtures = [], []
    for name in (*SCORES, 'hull'):
        summary, mix = solve(name, arms, baseline)
        results.append(summary)
        mixtures.extend(mix)
        print(name, summary['maximin_exact'], summary['maximin_gain'])
    out.mkdir(parents=True, exist_ok=True)
    save(out/'summary.csv', results)
    save(out/'mixture.csv', mixtures)
    save(out/'steps.csv', [dict(score=s, threshold=str(t),
         **{'gain_'+str(y): str(g) for y, g in zip(YEARS, gain, strict=True)}) for s, t, gain in arms])


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--check-raw', action='store_true')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Assertions must be enabled to check the certificates')
    run(args.out, args.check_raw)
