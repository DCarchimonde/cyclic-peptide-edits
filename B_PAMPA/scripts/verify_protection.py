"""Independent toy checks for uniform protection of interval gains.

Compares threshold partition enumeration to a compact max-flow LP. Each
synthetic partition is also evaluated on actual real-valued intervals.
"""
from argparse import ArgumentParser
from itertools import combinations, product
from pathlib import Path
import csv
import json
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def active(a, p):
    return len(a) >= 2 and sum(p[i] for i in a) > 0


def gain(s, p, low, high):
    best = max((low[i] for i in s), default=0.)
    return sum(p[i]*max(0., best-high[i]) for i in s)


def partition_rows(p, widths, panels, benchmarks):
    """Each candidate low, middle, high assignment is an actual witness."""
    width = np.array(widths, float)
    positive = width[width > 0.]
    eps = float(min(positive)) if len(positive) else 1.
    rows = []
    for labels in product(*[(-1, 0, 1) if h else (-1, 1) for h in width]):
        low = {i for i, x in enumerate(labels) if x == -1}
        high = {i for i, x in enumerate(labels) if x == 1}
        if not high or not low:
            continue
        x = np.where(np.array(labels) == -1, -width,
                     np.where(np.array(labels) == 1, eps+width, eps/2.))
        scores = []
        for s in [*panels, *benchmarks]:
            term = sum(p[i] for i in s & low) if s & high else 0.
            assert abs(gain(s, p, x-width, x+width) - eps*term) < 1.e-12
            scores.append(term)
        scale = max(scores[len(panels):])
        if scale > 0.:
            rows.append(np.array(scores[:len(panels)])/scale)
    return np.array(rows).reshape(-1, len(panels))


def worst_lp(rows, n):
    if not len(rows):
        return 1.
    lp = linprog(np.r_[np.zeros(n), -1.], A_ub=np.c_[-rows, np.ones(len(rows))],
                 b_ub=np.zeros(len(rows)), A_eq=np.array([[1.]*n+[0.]]), b_eq=[1.],
                 bounds=(0., 1.), method='highs')
    assert lp.success, lp.message
    return -lp.fun


def edge_rows(p, panels, benchmarks):
    pairs = {tuple(sorted((i, j))) for a in benchmarks for i in a for j in a if i != j and p[i] > 0.}
    return np.array([[float(i in s and j in s) for s in panels] for i, j in sorted(pairs)])


def compact(p, widths, panels, benchmarks):
    """Maximize rho jointly with one independent flow per (benchmark, high seed)."""
    n, m = len(p), len(panels)
    # q_0 ... q_(m-1), rho, followed by disjoint blocks of flow variables
    nex = m+1
    eq = [{i:1. for i in range(m)}]
    ub = []
    cap = []
    for a in benchmarks:
        if not active(a, p):
            continue
        for seed in sorted(a):
            source, sink = 2*n+m, 2*n+m+1
            conservation = [{} for _ in range(sink)]
            conservation[source][m] = -sum(p[i] for i in a)

            def arc(i, j, idx=None, coef=1.):
                nonlocal nex
                conservation[i][nex] = 1.
                if j != sink:
                    conservation[j][nex] = -1.
                row = {nex:1.}
                if idx is not None:
                    row[idx] = -coef
                ub.append(row)
                cap.append(1. if idx is None else 0.)
                nex += 1

            arc(source, seed)
            for i in range(n):
                arc(i, n+i)
                if widths[i] == 0.:
                    arc(n+i, i)
                if i in a:
                    arc(n+i, sink, m, p[i])
            for k, s in enumerate(panels):
                for i in sorted(s):
                    arc(i, 2*n+k)
                    arc(2*n+k, n+i, k, p[i])
            eq.extend(conservation)

    def sparse(rows):
        cells = [(i, j, v) for i, r in enumerate(rows) for j, v in r.items()]
        if not cells:
            return None
        i, j, v = zip(*cells)
        return coo_matrix((v, (i, j)), shape=(len(rows), nex)).tocsr()

    obj = np.zeros(nex)
    obj[m] = -1.
    lp = linprog(obj, A_ub=sparse(ub), b_ub=cap or None,
                 A_eq=sparse(eq), b_eq=np.r_[1., np.zeros(len(eq)-1)],
                 bounds=(0., 1.), method='highs')
    assert lp.success, lp.message
    return -lp.fun, lp.x[:m]


def tests(out):
    cases = []
    witnesses = union_checks = 0
    largest = 0.
    for n in (2, 3, 4):
        opts = set(range(n))
        pairs = list(map(set, combinations(range(n), 2)))
        panels_list = [pairs, pairs[1:] or [set()]]
        if n == 4:
            panels_list.append(list(map(set, combinations(range(n), 3))))
        for p0 in ([1.]*n, list(range(n)), [1.]+[0.]*(n-1)):
            p = np.array(p0)/sum(p0)
            for widths in product(*[(0., .25*(i+1)) for i in range(n)]):
                for case, panels in enumerate(panels_list):
                    # The benchmarks are feasible in the ambient budget.
                    # Some test lotteries deliberately restrict their support.
                    benchmarks = pairs if case != 1 else [pairs[0]]
                    rows = partition_rows(p, widths, panels, benchmarks)
                    witnesses += len(rows)
                    exact = worst_lp(rows, len(panels))
                    flow, q = compact(p, widths, panels, benchmarks)
                    value = min(rows@q, default=1.)
                    discrepancy = max(abs(flow-exact), abs(value-exact))
                    if all(widths):
                        edge = worst_lp(edge_rows(p, panels, benchmarks), len(panels))
                        discrepancy = max(discrepancy, abs(flow-edge))
                    assert discrepancy < 2.e-9, (flow, exact, value, p, widths, panels)
                    largest = max(largest, discrepancy)
                    union = set().union(*(a for a in benchmarks if active(a, p)))
                    for ix, s in enumerate(panels):
                        guarantee = min(rows[:, ix], default=1.)
                        assert abs(guarantee-float(union <= s)) < 2.e-9
                        union_checks += 1
                    cases.append(dict(n=n, mass=' '.join(map(str, p0)),
                                      halfwidth=' '.join(map(str, widths)), family=case,
                                      threshold_rows=len(rows), enumeration=exact, maxflow=flow,
                                      max_gap=discrepancy))
    p = np.ones(3)/3.
    panels = [{0, 2}, {1, 2}]
    zero = compact(p, [0.]*3, panels, [{0, 1}])[0]
    positive = compact(p, [1.]*3, panels, [{0, 1}])[0]
    assert abs(zero-.5) < 1.e-12 and positive == 0.
    # Adaptive counterexample in the note, tested on a finite grid.
    adaptive = 0
    for x in product(range(-4, 5), repeat=3):
        x = np.array(x)
        p = [.5, 0., .5]
        a = gain({0, 1}, p, x-1., x+1.)
        full = gain({0, 1, 2}, p, x-1., x+1.)
        partial = gain({0, 2}, p, x-1., x+1.)
        prob = .5 if x[2] <= x[0] else 1.
        assert prob*full + (1.-prob)*partial >= a
        adaptive += 1
    result = dict(lp_comparisons=len(cases), positive_threshold_rows=witnesses,
                  deterministic_checks=union_checks, max_abs_gap=largest,
                  substitution_example_exact=zero, substitution_example_positive=positive,
                  adaptive_example_states=adaptive)
    out.mkdir(parents=True, exist_ok=True)
    with (out/'protection_cases.csv').open('w', newline='') as fd:
        writer = csv.DictWriter(fd, fieldnames=list(cases[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(cases)
    (out/'protection_checks.json').write_text(json.dumps(result, indent=2)+'\n')
    print(result)


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--out', type=Path, required=True)
    tests(parser.parse_args().out)
