"""Post-fit first departures at the fixed eight-read budget. No rule changes."""
from pathlib import Path
import csv
import argparse
import sys
import json

HERE = Path(__file__).resolve().parent
PANEL = HERE.parent / 'panel'
sys.path.insert(0, str(PANEL))
from run import (np, softmax, inventory, download, finish, recourse,
                 follow, write, stress, checksum)


def first_departure(t, static, a=0., b=20.):
    """Return infimal previous maximum, its limiting transcript, first outsider."""
    S = set(static)
    def walk(node, history, c):
        if len(node) == 2:
            for j in node[0]:
                if j not in S:
                    return c, history, j
                history = history + [(j, a)]
            return b, [], None
        j, threshold, left, right = node
        if j not in S:
            return c, history, j
        candidates = []
        if a <= threshold:
            candidates.append(walk(left, history + [(j, a)], c))
        if threshold < b:
            u = max(a, np.nextafter(threshold, np.inf))
            candidates.append(walk(right, history + [(j, u)], max(threshold, c)))
        return min(candidates, key=lambda q: q[0])
    return walk(t, [], a)


def path(tree, x):
    order = []
    def ask(j):
        order.append(int(j))
        return x[j]
    follow(tree, ask)
    assert len(order) == len(set(order)) == 8
    return order


def witness(tree, static, n):
    c, prefix, gap = first_departure(tree, static)
    lo = np.zeros(n)
    zero = bool(set(path(tree, lo)) - set(static))
    if gap is None:
        assert c == 20. and not zero
        return c, False, False
    assert prefix and gap not in static
    for j, v in prefix:
        lo[j] = v
    hi = lo.copy()
    hi[gap] = 20.
    picked = path(tree, lo)
    assert picked[:len(prefix)+1] == [j for j, v in prefix]+[gap]
    lo[min(set(static)-set(picked))] = 20.
    assert path(tree, lo) == picked
    for x, expected in [(lo, c - 20.), (hi, 20. - c)]:
        observed = max(x[path(tree, x)]) - max(x[static])
        assert abs(observed - expected) <= 1.e-12, (observed, expected)
    return c, True, zero


def read(name):
    with (PANEL/'out'/name).open(newline='') as f:
        return list(csv.DictReader(f))


def generate(cache, out):
    download(cache)
    out.mkdir(exist_ok=True, parents=True)
    root = json.loads((PANEL/'out'/'manifest.json').read_text())
    for k, sha in root['hashes'].items():
        assert checksum((HERE if k == 'transfer.py' else PANEL)/k) == sha
    hist = {(x['src'], int(x['target']), x['arm']): x for x in read('certificates.csv') if x['k']=='8'}
    cases = {(x['src'], int(x['target']), x['arm']): x for x in read('cases.csv') if x['k']=='8'}
    details = []
    table = []
    for src in ('davis', 'kiba'):
        z = inventory(cache, src)
        values = 9-np.log10(z['values']) if src == 'davis' else z['values']
        assert 0 <= np.min(values) <= np.max(values) <= 20
        for i, fold in enumerate(z['fold']):
            idx = z['fold'] != fold
            train = values[idx]
            p = softmax(12*z['sim'][i, idx])
            static = finish(train, p, [], 8)
            assert '.'.join(map(str,static)) == cases[src,i,'greedy']['path']
            for method, radius in [('guard', .1), ('tree', 0.)]:
                tree, earlier = recourse(train, p, static, radius)
                c, exits, zero = witness(tree, static, train.shape[1])
                # Fresh calls on the historical profiles, without fitting again.
                gains = np.array([max(x[path(tree, x)]) - max(x[static]) for x in train])
                assert max(abs(gains)) <= 20-c+1.e-11
                fixed = stress(gains, p)
                wide = stress(gains, p, -20.)
                floor = min(c-20., min(gains))  # account for ulp-level differences
                tight = stress(gains, p, floor)
                assert wide['lower'] <= tight['lower']+1.e-11 <= fixed['lower']+2.e-11
                for name, value in [('nominal', fixed['nominal']), ('in_support', fixed['lower']),
                                    ('wider', wide['lower'])]:
                    assert abs(value - float(hist[src,i,method][name])) < 1.e-8
                    assert abs(value - earlier[name]) < 1.e-8
                assert '.'.join(map(str,path(tree,values[i]))) == cases[src,i,method]['path']
                details.append(dict(src=src, target=i, arm=method, zero=int(zero), exits=int(exits),
                                    c=float(c), nominal=fixed['nominal'], supported=fixed['lower'],
                                    generic=wide['lower'], sharp=tight['lower'],
                                    break_even=tight['break_even']))
        for arm in ['guard','tree']:
            rows = [q for q in details if q['src']==src and q['arm']==arm]
            def avg(k): return float(np.mean([q[k] for q in rows]))
            assert all(q['break_even'] is not None for q in rows)
            table.append(dict(src=src, arm=arm, n=len(rows), zero=sum(q['zero'] for q in rows),
                              never=sum(1-q['exits'] for q in rows),
                              positive_threshold=sum(q['c']>0 and q['exits'] for q in rows),
                              nominal=avg('nominal'), supported=avg('supported'), generic=avg('generic'),
                              sharp=avg('sharp'), sharp_positive=sum(q['sharp']>1.e-8 for q in rows),
                              median_break=float(np.median([q['break_even'] for q in rows])),
                              max_break=max(q['break_even'] for q in rows)))
            print(table[-1], flush=True)
    write(out/'departures.csv', details)
    write(out/'summary.csv', table)


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--cache', type=Path, required=True)
    a.add_argument('--out', type=Path, required=True)
    args=a.parse_args()
    generate(args.cache, args.out)
