"""Search for adversarial order mixtures numerically. See verify.py for exact proof."""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction
from itertools import permutations
from math import lcm
import numpy as np
from scipy.optimize import linprog
from verify import active, rename, M, R


def adversary(groups, cap):
    """Small equal-price systems only. Product identifiers must be contiguous from zero."""
    groups = tuple(sorted(tuple(sorted(g)) for g in groups))
    n = len(set().union(*groups))
    v = tuple(range(n))
    assert set().union(*groups) == set(v) and 2 <= cap < n <= 6
    orders = list(permutations(v))
    sym = [p for p in orders if rename(groups, p) == groups]

    @lru_cache(None)
    def canonical(h):
        return min(tuple(p[j] for j in h) for p in sym)

    states = [h for k in range(cap+1) for h in permutations(v,k) if canonical(h)==h]
    tests = [(s,e) for s in orders if canonical(s)==s for e in sorted(active(groups,s))]
    index = {h:len(tests)+i for i,h in enumerate(states)}
    constraints = []
    for h in states:
        if len(h) == cap:
            # The LP mixes orbits with equal shares within an orbit. Terminal
            # payoffs use one representative state, so divide by the orbit size.
            q = defaultdict(int)
            for i,(s,e) in enumerate(tests):
                for p in sym:
                    if p[e[0]] in h and p[e[1]] in h and tuple(p[j] for j in s if p[j] in h)==h:
                        q[i] += 1
            q[index[h]] = -len(sym)
            constraints.append(q)
        else:
            for i in v:
                if i in h:
                    continue
                q = defaultdict(int)
                for k in range(len(h)+1):
                    q[index[canonical(h[:k]+(i,)+h[k:])]] += 1
                q[index[h]] -= 1
                constraints.append(q)
    ncols = len(tests)+len(states)
    a = np.array([[row.get(k,0) for k in range(ncols)] for row in constraints])
    c = np.zeros(ncols)
    c[index[()]] = 1
    sol = linprog(c,a,np.zeros(len(a)),A_eq=[[1]*len(tests)+[0]*len(states)],b_eq=[1])
    assert sol.success, sol.message
    weights = [(s,e,Fraction(x).limit_denominator(10**6)) for (s,e),x in zip(tests,sol.x) if x>1e-9]
    denominator = lcm(*(x.denominator for _,_,x in weights))
    return sol.fun, [(s,e,int(x*denominator)) for s,e,x in weights]


if __name__ == '__main__':
    for n,b in [(5,4),(6,4),(6,5)]:
        value,mix = adversary(M[n],b)
        assert abs(value-float(R[n,b])) < 1e-9
        print(n,b,value,mix)
