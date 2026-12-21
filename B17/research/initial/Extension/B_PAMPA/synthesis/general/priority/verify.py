"""Exact checks of the two marginal identities and the budget reversal.

Use the standard library with assertions enabled. All finite score tables
below are synthetic and have equally likely rows. Keep the moments in
integer units of 1 / (number of rows) until reporting the final example.
"""
from functools import lru_cache
from fractions import Fraction
from itertools import product
import json
import random


def costs(b):
    """Minimum directed forest from each nonempty root mask by extension."""
    n = len(b)
    full = (1 << n) - 1

    @lru_cache(None)
    def value(mask):
        if mask == full:
            return 0
        return min(b[j][i] + value(mask | (1 << i))
                   for j in range(n) if mask & (1 << j)
                   for i in range(n) if not mask & (1 << i))

    return value


def compare(b, rows=None):
    n = len(b)
    r = costs(b)
    if rows is not None:
        mu = [sum(row[i] for row in rows) for i in range(n)]
        q = [[sum(min(row[i], row[j]) for row in rows)
              for j in range(n)] for i in range(n)]
        assert all(b[j][i] == mu[i] - q[i][j]
                   for j in range(n) for i in range(n))
        # Independent widest-path calculation.
        closure = [row.copy() for row in q]
        for k in range(n):
            for i in range(n):
                for j in range(n):
                    closure[i][j] = max(closure[i][j],
                                        min(closure[i][k], closure[k][j]))
    checks = 0
    for mask in range(1, (1 << n)-1):
        members = [j for j in range(n) if mask & (1 << j)]
        for i in range(n):
            if i in members:
                continue
            checks += 1
            marginal = r(mask) - r(mask | (1 << i))
            assert marginal == min(r(1 << j)-r((1 << j) | (1 << i))
                                   for j in members)
            if rows is None:
                continue
            true_gain = sum(max(0, row[i] - max(row[j] for j in members))
                            for row in rows)
            direct = max(q[i][j] for j in members)
            path = max(closure[i][j] for j in members)
            mixed = sum(max(min(row[i], row[j]) for j in members) for row in rows)
            assert marginal == mu[i] - path
            assert marginal - true_gain == (mixed - direct) - (path - direct)
            assert mixed >= direct and path >= direct
    return checks


def moments(rows):
    n = len(rows[0])
    return [[sum(max(row[i]-row[j], 0) for row in rows)
             for i in range(n)] for j in range(n)]


def budget():
    # Three exchangeable triples. Each product succeeds on three of four
    # equally likely independent draws. A skipped group uses its leader.
    rows = list(product((0, 1, 1, 1), repeat=3))
    b = moments(rows)
    r = costs(b)
    assert b[0][1] == 12 and len(rows) == 64
    robust = {}
    nominal = {}
    for m in (0, 2, 3):
        k = max(m, 1)
        robust[m] = Fraction(r((1 << k)-1), len(rows))
        nominal[m] = Fraction(sum(max(v)-max(v[:k]) for v in rows), len(rows))
    affordable = [counts for counts in product((0, 2, 3), repeat=3)
                  if sum(counts) <= 6]
    def best(table):
        scores = {c: sum(table[m] for m in c)/3 for c in affordable}
        return {c for c, v in scores.items() if v == min(scores.values())}
    assert best(robust) == {(0, 3, 3), (3, 0, 3), (3, 3, 0)}
    assert best(nominal) == {(2, 2, 2)}
    assert nominal[0]/3 == Fraction(5, 64)
    assert nominal[2] == Fraction(3, 64)
    # A third product provides an indirect route between complements.
    opposite = [(a, 1-a, z) for a, z in product((0, 1), repeat=2)]
    br = moments(opposite)
    rr = costs(br)
    assert Fraction(rr(1)-rr(3), 4) == Fraction(1, 4)
    assert Fraction(br[0][1], 4) == Fraction(1, 2)
    return dict(nominal_loss_forest=str(nominal[0]/3),
                nominal_loss_pairs=str(nominal[2]),
                feasible_count_vectors=len(affordable))


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    rng = random.Random(1481)
    stats = dict(directed_instances=0, directed_marginals=0,
                 nominal_instances=0, nominal_marginals=0)
    for n in range(2, 9):
        for t in range(20):
            b = [[0 if i == j else rng.randrange([2, 5, 83, 5000][t % 4])
                  for i in range(n)] for j in range(n)]
            stats['directed_instances'] += 1
            stats['directed_marginals'] += compare(b)
            rows = [[rng.randrange(-8, 9) for i in range(n)]
                    for _ in range(1 + t % 10)]
            stats['nominal_instances'] += 1
            stats['nominal_marginals'] += compare(moments(rows), rows)
    print(json.dumps(dict(**stats, **budget()), indent=2))


if __name__ == '__main__':
    main()
