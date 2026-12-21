"""Exact saddle certificate for the one-group example. Run python toy/verify.py."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import json

NAMES = "LABC"
STATES = [(0, 4, -5, -5)] * 2 + [(0, -3, 3, -5)] * 3 + [(0, -3, -5, 15)]
N = len(STATES)


def require(truth):
    if not truth:
        raise ArithmeticError("Saddle certificate failed.")


def regrets(pair):
    return tuple(max(row) - max(row[i] for i in pair) for row in STATES)


def gain(first, other, cuts, params):
    eta, *s = params
    def f(r):
        return eta * int(r > 0) + sum(
            rate * max(0, min(r, hi) - lo)
            for rate, lo, hi in zip(s, cuts, cuts[1:])
        )
    return (sum(map(f, first)) - sum(map(f, other))) / F(N)


def check():
    mu = tuple(sum(col) / F(N) for col in zip(*STATES))
    require(mu == (0, F(-2, 3), -1, F(-5, 3)))
    order = sorted(range(len(mu)), key=mu.__getitem__, reverse=True)
    leader = order[0]
    plans = {"".join(NAMES[j] for j in pair): regrets(pair)
             for pair in combinations(order, 2) if leader in pair}
    require(tuple(plans) == ("LA", "LB", "LC"))
    cuts = sorted(set().union(*plans.values()) | {0})
    require(cuts == [0, 3, 4, 15])
    # The slope only enters through its average in each interval.
    # These are the vertices of the complete finite penalty box.
    extremes = list(product((0, 1), *([(1, 3)] * (len(cuts) - 1))))
    rows = [{k: gain(plans["LA"], v, cuts, theta)
             for k, v in plans.items()} for theta in extremes]
    pure = {k: min(row[k] for row in rows) for k in plans}
    require(pure == {"LA": 0, "LB": F(-1, 2), "LC": F(-1, 3)})
    mix = {"LA": 0, "LB": F(1, 2), "LC": F(1, 2)}
    require(sum(mix.values()) == 1 and min(mix.values()) >= 0)
    lower = min(sum(mix[k] * row[k] for k in mix) for row in rows)
    fixed_penalty = (0, F(7, 3), 3, 1)
    require(0 <= fixed_penalty[0] <= 1 and
            all(1 <= x <= 3 for x in fixed_penalty[1:]))
    upper_vector = {k: gain(plans["LA"], v, cuts, fixed_penalty)
                    for k, v in plans.items()}
    require(upper_vector == {"LA": 0, "LB": F(1, 6), "LC": F(1, 6)})
    require(max(pure.values()) < lower == max(upper_vector.values()) == F(1, 6))
    # Cross-check via the empirical regret CDF at every distinct cut.
    cdf_counts = {}
    for t in cuts:
        raw = {k: sum(r <= t for r in v) for k, v in plans.items()}
        cdf_counts[t] = sum(mix[k] * raw[k] for k in plans) - raw["LA"]
    require(list(cdf_counts.values()) == [0, F(-3, 2), F(1, 2), 0])
    integrated = (min(cdf_counts[0], 0)
                  + sum(min(cdf_counts[x], 3*cdf_counts[x]) * (y-x)
                        for x, y in zip(cuts, cuts[1:]))) / F(N)
    require(integrated == lower)
    return dict(states=N, probability_each=str(F(1, N)), means=dict(zip(NAMES, mu)),
                regret_counts={k: dict(Counter(v)) for k, v in plans.items()},
                penalty_vertices=len(extremes), pure_minima=pure, optimal_mix=mix,
                cuts=cuts, mixed_cdf_difference={k: v/F(N) for k,v in cdf_counts.items()},
                adversary_eta_and_slopes=fixed_penalty,
                dual_gains=upper_vector, certified_value=integrated)


if __name__ == "__main__":
    print(json.dumps(check(), indent=2, default=str))
