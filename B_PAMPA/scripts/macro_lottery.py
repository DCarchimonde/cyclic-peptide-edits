"""Exact-spend uniform subsets excluding singletons, with zero-width protected reads.

The distribution of sets depends on menu sizes and spend alone. Integer
coefficients count all sets. Only the final expectations use floating point.
Run this module directly for self-contained synthetic checks.
"""
from functools import lru_cache
from itertools import combinations
from math import comb, fsum, prod
from operator import index

import numpy as np


@lru_cache(maxsize=16)
def _counts(sizes):
    """Return the product polynomial and the quotient for each distinct size."""
    terms = {m: [(j, comb(m, j)) for j in range(2, m+1)] for m in set(sizes)}
    total = [1]
    for m in sizes:
        nxt = total + [0]*m
        for j, coefficient in terms[m]:
            for i, v in enumerate(total):
                nxt[i+j] += v*coefficient
        total = nxt
    # Constant coefficient 1 permits exact integer series division.
    quotients = {}
    for m in sorted(terms):
        q = []
        for d, v in enumerate(total):
            a = v - sum(c*q[d-j] for j, c in terms[m] if j <= d)
            if d < len(total)-m:
                assert a >= 0
            else:
                assert a == 0
            q.append(a)
        quotients[m] = q[:len(total)-m]
    return total, quotients


@lru_cache(maxsize=128)
def _coefficients(sizes, k):
    total, other = _counts(sizes)
    n = total[k]
    if n == 0:
        raise ValueError('No subset of this size avoids singleton reads')
    rank_weights = {}
    for m, q in other.items():
        # A particular within-menu subset of size h occurs in q[k-h] sets.
        multiplicity = [(h, q[k-h]) for h in range(m+1)
                        if h != 1 and 0 <= k-h < len(q) and q[k-h]]
        assert sum(comb(m, h)*v for h, v in multiplicity) == n
        keep = sum(comb(m-1, h)*v for h, v in multiplicity)
        diagonal, lower = [], []
        for j in range(m):
            # The score at ascending rank j survives if unpurchased, or if j
            # is the highest purchased rank. Each lower purchased incumbent
            # transfers its mass to j when j is highest.
            d = keep + sum(comb(j, h-1)*v for h, v in multiplicity if h >= 2)
            a = sum(comb(j-1, h-2)*v for h, v in multiplicity if j and h >= 2)
            diagonal.append(d)
            lower.append(a)
        assert all(diagonal[j]+sum(lower[j+1:]) == n for j in range(m))
        rank_weights[m] = (np.array([d/n for d in diagonal]),
                           np.array([a/n for a in lower]))
    return n, rank_weights


def lottery(groups, p, y, k):
    """Average regret and top-hit over every admissible set of exactly k options.

    Groups are disjoint one-dimensional integer index arrays. Rows outside
    their union are ignored. Each menu's nonnegative prior probabilities
    must sum to one. Scores increase with preference. Every menu has equal
    weight. A hit uses the archived 1e-7 tolerance. No outcome selects a set.
    """
    p = np.asarray(p, dtype=float)
    y = np.asarray(y, dtype=float)
    if p.ndim != 1 or y.shape != p.shape:
        raise ValueError('Expected equally sized one-dimensional p and y')
    ids = [np.asarray(g) for g in groups]
    if not ids or any(g.ndim != 1 or len(g) < 2 or g.dtype.kind not in 'iu' for g in ids):
        raise ValueError('Expected nonempty list of integer menus, each of length >=2')
    union = np.concatenate(ids)
    if union.min() < 0 or union.max() >= len(p) or len(np.unique(union)) != len(union):
        raise ValueError('Menu indices must be disjoint and in bounds')
    if not np.isfinite(y[union]).all() or not np.isfinite(p[union]).all() or (p[union] < 0).any():
        raise ValueError('Nonfinite scores or invalid probabilities')
    k = index(k)
    if not 0 <= k <= len(union):
        raise ValueError('Spend outside the candidate pool')
    count, weights = _coefficients(tuple(sorted(map(len,ids))), k)
    regrets, hits = [], []
    for g in ids:
        order = g[np.argsort(y[g], kind='stable')]
        prior = p[order]
        if abs(prior.sum()-1.) > 1.e-10:
            raise ValueError('Each prior must sum to one')
        diag, below = weights[len(g)]
        mass = diag*prior + below*np.r_[0., np.cumsum(prior[:-1])]
        assert abs(mass.sum()-1.) < 2.e-10
        gap = y[order[-1]] - y[order]
        regrets.append(float(mass@gap))
        hits.append(float(mass@(gap <= 1.e-7)))
    return dict(regret=fsum(regrets)/len(ids), hit=fsum(hits)/len(ids), ways=str(count))


def _selftest():
    """Exhaustive independent scoring for small tables and a synthetic large table."""
    rng = np.random.default_rng(20261214)
    err = 0.
    checks = 0
    infeasible = 0
    for sizes in ((2,2,2),(2,3,4),(3,5),(2,9),(4,3,3)):
        n = sum(sizes)
        groups = np.split(rng.permutation(n), np.cumsum(sizes)[:-1])
        p = np.zeros(n)
        y = rng.integers(-3,4,size=n).astype(float)
        y[groups[-1][0]] = y[groups[-1][1]] + 5.e-8
        for g in groups:
            p[g] = rng.dirichlet(np.ones(len(g)))
        for k in range(n+1):
            r = h = 0.
            w = 0
            for subset in combinations(range(n), k):
                observed = [list(set(g).intersection(subset)) for g in groups]
                if any(len(q)==1 for q in observed):
                    continue
                w += 1
                for g, visible in zip(groups, observed):
                    decision = p.copy()
                    if visible:
                        best = max(visible, key=lambda i:y[i])
                        for i in visible:
                            if y[i] < y[best]:
                                decision[best] += decision[i]
                                decision[i] = 0.
                    diff = y[g].max()-y[g]
                    r += decision[g]@diff
                    h += decision[g]@(diff<=1.e-7)
            if w:
                got = lottery(groups,p,y,k)
                assert int(got['ways'])==w
                err = max(err,abs(got['regret']-r/w/len(groups)),
                          abs(got['hit']-h/w/len(groups)))
                checks += 1
            else:
                try:
                    lottery(groups,p,y,k)
                except ValueError:
                    infeasible += 1
                else:
                    raise AssertionError('Impossible spend accepted')
    assert err < 1.e-12
    sizes = list(range(2,10)) + [3]*187 + [2]*44
    assert len(sizes)==239 and sum(sizes)==693
    groups = np.split(rng.permutation(693), np.cumsum(sizes)[:-1])
    p = np.zeros(693)
    y = rng.normal(size=693)
    for g in groups:p[g]=1./len(g)
    zero = lottery(groups,p,y,0)
    assert zero['ways']=='1' and abs(zero['regret']-np.mean([y[g].max()-y[g].mean() for g in groups]))<1.e-12
    for k in (69,172,173,346,519,693):
        out=lottery(groups,p,y,k)
        assert 0 <= out['regret'] <= zero['regret'] and 0. <= out['hit'] <= 1.+1.e-12
    assert out['ways']=='1' and out['regret']==0. and abs(out['hit']-1.)<1.e-12
    assert sum(_counts(tuple(sorted(sizes)))[0])==prod(2**m-m for m in sizes)
    print(dict(synthetic_exact_checks=checks, infeasible_checks=infeasible,
               max_absolute_error=float(err), synthetic_large_options=693,
               synthetic_large_menus=239, synthetic_full=out))


if __name__=='__main__':
    _selftest()
