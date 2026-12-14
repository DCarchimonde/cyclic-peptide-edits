"""Offline checks of nine archived analyses. See REPLAY.md for full recomputation."""
import argparse
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path
from statistics import fmean

BASE = Path(__file__).resolve().parent


def read(path):
    return json.loads((BASE / path).read_bytes())


def rows(path, n=None):
    with (BASE / (path + '.csv')).open(encoding='utf8', newline='') as f:
        data = list(csv.DictReader(f))
    assert data and (n is None or len(data) == n), (path, len(data), n)
    return data


def check_hash(path, expected, normalize=False):
    b = (BASE / path).read_bytes()
    found = hashlib.sha256(b.replace(b'\r\n', b'\n') if normalize else b).hexdigest()
    assert found == expected, (path, found, expected)


def near(x, y):
    assert math.isclose(float(x), float(y), abs_tol=1e-9, rel_tol=1e-9), (x, y)


def mean(data, field):
    return fmean(float(r[field]) for r in data)


def group(data, fields):
    by = defaultdict(list)
    for r in data:
        by[tuple(r[k] for k in fields.split())].append(r)
    return by


def archive():
    parents = rows('archive/double_by_parent', 73)
    sub = [r for r in parents if int(r['n']) > 2]
    assert Counter(r['n'] for r in sub) == {'3': 22, '4': 1}
    assert len({i for r in sub for i in r['products'].split()}) == 70
    s, = [r for r in rows('archive/double_summary') if (r['group'], r['study']) == ('incomplete', 'all')]
    for field in ('additive', 'top_two', 'random_pair', 'random_challenger'):
        near(s[field], mean(sub, field))
    b, = rows('archive/double_bootstrap', 1)
    near(b['difference'], float(s['top_two']) - float(s['random_challenger']))
    assert b['draws'] == '20000' and float(b['lower']) < 0 < float(b['upper'])
    return '23 parents with 70 double products'


def geometry():
    hist = rows('geometry/out/history', 64)
    gains = rows('geometry/out/benefit', 8)
    assert len({r['group'] for r in gains}) == 3
    near(mean(hist, 'extra'), mean(gains, 'weighted_gain') * 8 / 64)
    for r in hist + rows('geometry/out/panels', 72):
        near(float(r.get('full_only', r['complete'])) - float(r['partial']), r['extra'])
        assert float(r['extra']) >= 0
        if r.get('stratum') == 'binary':
            near(r['extra'], 0)
    for r in rows('geometry/out/laws', 240):
        near(F(r['rho']), r['lp'])
        assert sum(F(x.split(':')[1]) for x in r['distribution'].split()) == 1
    pairs = group(rows('geometry/out/pairs', 258), 'source')
    for s in rows('geometry/out/paired_summary', 3):
        part = pairs[s['source'],]
        assert int(s['groups']) == len(part)
        for field in ('prior', 'rho', 'all_pairs', 'supported_pairs', 'leaders'):
            near(s[field], mean(part, field))
    return '240 probability laws and 258 nonbinary pair comparisons'


def theory():
    c = read('theory/checks.json')
    games = rows('theory/adaptive_bounds', 64)
    assert Counter(g['justification'] for g in games) == c['modes']
    assert sum(int(g['maximal_panels']) for g in games) == c['maximal_panels_priced'] == 65642
    assert c['five_option_trees'] * math.factorial(5) == c['five_option_paths'] == 691200
    hist = group(rows('geometry/out/history'), 'team cap')
    assert len(hist) == len(group(games, 'team cap')) == 64
    assert sum(int(g['groups']) for g in games if g['cap'] == '2') == 21
    assert sum(int(g['products']) for g in games if g['cap'] == '2') == 42
    for g in games:
        n, m = int(g['products']), int(g['cap'])
        # 'products' in history counts purchases, while the bounds use inventory size.
        assert int(hist[g['team'], g['cap']][0]['products']) <= min(n, m)
        assert math.comb(n, min(n, m)) == int(g['maximal_panels'])
        assert 0 < F(g['exact_fraction']) <= min(1, F(m, n))
    return '64 games and 65,642 maximal panels'


def reference():
    cells = rows('reference/results/cells', 7680)
    stops = rows('reference/results/stopping', 2880)
    for r in cells + stops:
        assert 0 <= int(r['refs']) + int(r['price']) * int(r['direct']) == int(r['spend']) <= int(r['cap'])
    for r in stops:
        near(r['net_gain'], float(r['full_regret']) - float(r['regret'])
             + float(r['penalty']) * (int(r['full_spend']) - int(r['spend'])))
    by = group(cells, 'pool prior price policy')
    for r in rows('reference/results/summary', 120):
        sub = by[r['pool'], r['prior'], r['price'], r['policy']]
        assert len(group(sub, 'team cap')) == len(sub) == 64
        for field in ('regret', 'spend', 'hit'):
            near(r[field], mean(sub, field))
    for r in rows('geometry/out/price', 144):
        assert int(r['qualifies']) == (float(r['omission']) <= .02)
        if float(r['repeat_radius']) == 0:
            block = by['drop_mixed', 'NH', '1', 'joint_' + r['mode']]
            near(r['mean'], mean([v for v in block if v['cap'] == r['cap']], 'regret'))
    matched = rows('reference/results/equal_spend', 64)
    assert all(r['V_count'] == r['KG_count'] for r in matched)
    for k in ('V', 'KG'):
        near(mean(matched, k + '_regret'), read('reference/results/checks.json')['matched_regret_' + k])
    return '7,680 budget cells, 2,880 stopping decisions and 64 equal-spend comparisons'


def robust():
    data = {k: rows('robust/results/' + k, n) for k, n in read('robust/results/checks.json')['counts'].items()}
    for r in data['bounds']:
        assert float(r['closed_gate']) >= float(r['guarded_floor']) - 1e-9
    for r in data['paired']:
        near(float(r['gain_complete_over_prior']) + float(r['extra_mean']), r['gain_all_over_prior'])
        assert abs(float(r['extra_mean']) - float(r['extra_exact'])) <= 6 * float(r['extra_mcse']) + 1e-9
    h, = [r for r in data['frontiers'] if (r['study'], r['cap']) == ('history', 'all')]
    near(h['both'], .02339285714)
    near(h['incremental'], mean(rows('geometry/out/history'), 'extra'))
    return 'stress bounds, paired simulations and historical crossover'


def adaptive():
    for csv_name, log_name, key, n in [('profiles', 'traces', 'steps', 550),
                                        ('bellman', 'bellman_orders', 'orders', 40)]:
        logs = read('adaptive/out/' + log_name + '.json')
        assert len(logs) == n
        for r, log in zip(rows('adaptive/out/' + csv_name, n), logs):
            for k in set(log) - {key}:
                if k == 'price':
                    near(r[k], log[k])
                else:
                    assert str(log[k]) == r[k], (k, log[k], r[k])
            ids = [i for action in log[key] for i in action]
            assert len(ids) == len(set(ids)) == int(r['reads'])
            near(r['penalized_loss'], float(r['loss']) + len(ids) * float(r['price']) / int(r.get('n') or r['groups']))
            if key == 'steps':
                assert len(ids) + int(r['unspent']) == int(r['cap'])
    for pair in group(rows('adaptive/out/bellman'), 'study price').values():
        v = {r['policy']: float(r['expected_net_improvement']) for r in pair}
        assert v['optional'] + 1e-8 >= v['fixed']
    return '550 sequential schedules and 40 priced orders'


def transfer():
    lock = read('transfer/LOCK.json')
    assert lock == read('transfer/frozen/manifest.json')
    check_hash('transfer/plan.py', lock['code'])
    check_hash('transfer/PROTOCOL.md', lock['protocol'])
    for src, details in lock['sources'].items():
        check_hash('transfer/frozen/' + src + '.json', details['plan'])
    changes = group(rows('transfer/results/changes', 1312), 'test')
    for r in rows('transfer/results/summary', 96):
        if r['policy'] == 'pair':
            part = changes[r['test'],]
            assert len(part) * 2 == int(r['reads']) == int(r['menus']) * 2
            near(r['loss'], mean(part, 'paired_loss'))
            near(r['mean_gain'], mean(part, 'gain'))
    for r in rows('transfer/results/pooled', 64):
        assert int(r['used_reads']) <= int(r['reads']) == 2 * len(changes[r['test'],])
        if r['plan'] == 'locked_pair':
            near(r['loss'], mean(changes[r['test'],], 'paired_loss'))
    return 'three frozen plans, six evaluation directions and four pooled-budget seeds'


def retention():
    seal = read('retention/frozen/seal.json')
    first = read('retention/provenance/first_seal.json')
    check_hash('retention/PROTOCOL.md', seal['protocol'])
    for name, digest in seal['code'].items():
        folder = 'transfer' if name in ('plan.py', 'pooled.py') else 'retention'
        check_hash(folder + '/' + name, digest)
    for src, spec in seal['datasets'].items():
        if 'plan' in spec:
            assert spec['plan'] == first['datasets'][src]['plan']
            check_hash('retention/frozen/' + src + '.json', spec['plan'])
    detail = group(rows('retention/out/groups', 1842), 'src mode')
    for r in rows('retention/out/scores', 18):
        part = detail[r['src'], r['method']]
        assert len(part) == int(r['menus']) == seal['datasets'][r['src']]['counts']['groups']
        assert sum(int(v['reads']) for v in part) == int(r['spend']) == (0 if r['method'] == 'prior' else 2 * len(part))
        near(r['loss'], mean(part, 'loss'))
        near(r['ratio'], float(r['loss']) / mean(detail[r['src'], 'prior'], 'loss'))
    return 'three preserved plans and six policies on 307 retention menus'


def transductive():
    cells = rows('transductive/results/cells', 192)
    by = {(v['team'], v['cap'], v['rule']): v for v in cells}
    assert len(by) == 192
    totals = rows('transductive/results/summary', 3)
    for v in totals:
        subset = [d for d in cells if d['rule'] == v['rule']]
        assert len(subset) == 64
        for k in ('regret', 'n', 'hit', 'G', 'V'):
            near(v[k], mean(subset, k))
    diffs = 0
    for (team, cap, rule), v in by.items():
        if rule != 'V':
            continue
        g, old = by[team, cap, 'G'], by[team, cap, 'greedy']
        assert set(v['products'].split()) == set(old['products'].split())
        for a, b, k in [(v, g, 'V'), (g, v, 'G')]:
            assert float(a[k]) <= float(b[k]) + 1e-10
        diffs += set(v['products'].split()) != set(g['products'].split())
    assert diffs == 9 and read('transductive/results/checks.json')['total'] == 2056
    return 'exact G and V designs and greedy V on 64 cases'


def upstream():
    ref = read('reference/results/input_hashes.json')
    stress = read('robust/results/checks.json')['input_sha256_lf']
    for source in (ref, stress):
        for name, digest in source.items():
            check_hash(BASE.parent / name, digest, normalize=True)
    return f'{len(ref.keys() | stress.keys())} distinct parent files, normalized line endings'


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run Python with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--upstream', action='store_true', help='also require the historical B_PAMPA files')
    checks = [archive, geometry, theory, reference, robust, adaptive, transfer, retention, transductive]
    if parser.parse_args().upstream:
        checks.append(upstream)
    for check in checks:
        print(f'PASS {check.__name__:10} {check()}')
