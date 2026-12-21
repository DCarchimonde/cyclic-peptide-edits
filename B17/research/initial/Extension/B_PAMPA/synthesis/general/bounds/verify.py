"""Enumeration independent of the mass-transfer and first-departure arguments."""
from itertools import product
from math import isclose
from fractions import Fraction as F
from transfer import stress


def close(x, y):
    assert isclose(x, float(y), rel_tol=2e-12, abs_tol=2e-12), (x, y)


def compositions(n, k):
    if k == 1:
        yield (n,)
    else:
        for x in range(n + 1):
            for tail in compositions(n - x, k - 1):
                yield (x,) + tail


def grids():
    # Nominal probabilities in multiples of 1/5 and three positive atoms.
    # Fourth atom is outside the archive with score advantage -2.
    n, cases, curves = 5, 0, 0
    for nominal in compositions(n, 3):
        if min(nominal) == 0:
            continue
        base = nominal + (0,)
        tv = [(q, sum(abs(x - y) for x, y in zip(q, base)) // 2)
              for q in compositions(n, 4)]
        for d in product((-1, 0, 1), repeat=3):
            scores = d + (-2,)
            qs = [(sum(x * y for x, y in zip(q, scores)), e, q[3]) for q, e in tv]
            for cap in range(n + 1):
                exact = []
                for e in range(n + 1):
                    best = min(v for v, moved, out in qs if moved <= e and out <= cap)
                    exact.append(best)
                    z = stress(d, nominal, -2, e / n, cap / n)
                    close(z['lower'], F(best, n))
                    close(z['nominal'], F(exact[0], n))
                    if cap == 0:
                        close(stress(d, nominal, radius=e / n)['lower'], F(best, n))
                    cases += 1
                # Interpolate between adjacent grid radii. All changes in
                # active capacities occur at multiples of 1/n.
                if exact[0] <= 0:
                    close(z['break_even'], 0)
                elif exact[-1] > 0:
                    assert z['break_even'] is None
                else:
                    j = next(i for i, b in enumerate(exact) if b <= 0)
                    x = F(exact[j - 1], exact[j - 1] - exact[j])
                    close(z['break_even'], (j - 1 + x) / n)
                curves += 1
    return cases, curves


def policies():
    # All reachable deterministic k=3 policies on {0,1,2}^4 with first
    # product 0. Static policy uses products 0, 1, 2.
    choices = []
    indices = [1, 2, 3]
    for second in indices:
        remaining = [i for i in indices if i != second]
        for third in product(remaining, repeat=3):
            choices.append((second, third))
    count = 0
    rows = list(product(range(3), repeat=4))
    for policy in product(choices, repeat=3):
        c = 2
        for x, (j, rule) in enumerate(policy):
            if j == 3:
                c = min(c, x)
            else:
                for y, last in enumerate(rule):
                    if last == 3:
                        c = min(c, max(x, y))
        lo, hi = 3, -3
        for h in rows:
            j, rule = policy[h[0]]
            k = rule[h[j]]
            d = max(h[0], h[j], h[k]) - max(h[:3])
            lo, hi = min(lo, d), max(hi, d)
        assert (lo, hi) == (c - 2, 2 - c)
        count += 1
    return count, count * len(rows)


def example():
    h = [(1, 1, 2), (0, 1, 2)]
    d = [max(x[0], x[2 if x[0] >= 1 else 1]) - max(x[:2]) for x in h]
    for lower, value, crossing in [(None, F(2, 5), F(3, 5)),
                                    (-1, F(1, 5), F(3, 10)),
                                    (-2, 0, F(1, 5))]:
        z = stress(d, [3, 2], lower, .2)
        for s, x in zip(('nominal', 'lower', 'break_even'), [F(3, 5), value, crossing]):
            close(z[s], x)
    assert stress([0, 0])['break_even'] == 0
    assert stress([0, 1])['break_even'] == .5
    assert stress([-1, 1], [0, 1])['break_even'] is None
    assert stress([1, 1], floor=-1, outside=.2)['break_even'] is None
    close(stress([1, 1], floor=-1, outside=.5)['break_even'], .5)
    for args in [([],), ([1], [-1]), ([1], [0]), ([0, 1], [1]),
                 ([1], None, 2), ([1], None, 0, 1.1), ([0], None, 0, .1, -.1)]:
        try:
            stress(*args)
        except ValueError:
            continue
        raise AssertionError(args)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    example()
    cases, curves = grids()
    print('PASS exact grid optima', cases, 'break-even curves', curves)
    count, rows = policies()
    print('PASS first-departure envelopes', count, 'policies over', rows, 'policy–row pairs')


def stored():
    import csv
    from pathlib import Path
    from statistics import mean, median
    here = Path(__file__).resolve().parent

    def rows(file):
        with file.open(encoding='utf-8', newline='') as f:
            return list(csv.DictReader(f))

    cert = {(v['src'], v['arm'], v['target']): v
            for v in rows(here.parent/'panel'/'out'/'certificates.csv') if v['k'] == '8'}
    details = rows(here/'out'/'departures.csv')
    summaries = rows(here/'out'/'summary.csv')
    assert len(details) == len(cert) == 992 and len(summaries) == 4
    seen = set()
    for x in details:
        key = x['src'], x['arm'], x['target']
        assert key not in seen
        seen.add(key)
        r = cert[key]
        c = float(x['c'])
        assert 0 <= c <= 20 and int(x['exits']) == 1
        assert bool(int(x['zero'])) == (c == 0.)
        assert float(x['generic']) <= float(x['sharp']) + 1.e-9
        assert float(x['sharp']) <= float(x['supported']) + 1.e-9
        for field, ref in [('nominal', 'nominal'), ('supported', 'in_support'),
                           ('generic', 'wider')]:
            assert abs(float(x[field]) - float(r[ref])) < 1.e-9
        # No off-support cap. Changing the floor increases the bound by e*c.
        assert abs(float(x['sharp']) - float(x['generic']) - .1*c) < 2.e-9
        assert 0 <= float(x['break_even']) < .1
    for s in summaries:
        subset = [x for x in details if x['src'] == s['src'] and x['arm'] == s['arm']]
        assert len(subset) == int(s['n'])
        assert int(s['never']) == 0
        assert int(s['zero']) == sum(int(x['zero']) for x in subset)
        assert int(s['positive_threshold']) == len(subset) - int(s['zero'])
        assert int(s['sharp_positive']) == sum(float(x['sharp']) > 1.e-8 for x in subset)
        for field in ('nominal', 'supported', 'generic', 'sharp'):
            assert abs(mean(float(x[field]) for x in subset)-float(s[field])) < 2.e-9
        for fn, field in [(median, 'median_break'), (max, 'max_break')]:
            assert abs(fn(float(x['break_even']) for x in subset)-float(s[field])) < 2.e-9
    print('PASS archived eight-read first departures and TV identities', len(seen))


if __name__=='__main__':
    stored()
