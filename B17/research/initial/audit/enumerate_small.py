"""Small independent integer enumerations for the statements in S20, S22."""
from itertools import product, permutations, combinations
from collections import Counter, defaultdict
from functools import cache
from fractions import Fraction as F

groups = {frozenset(t) for t in [(0,1,2),(0,3,5),(1,3,4),(2,4,5)]}
orders = list(permutations(range(6)))
adj = {frozenset(t) for g in groups for t in combinations(g,2)}
def active(order):
    cover = set()
    for t in groups:
        winner=max(t,key=order.index)
        cover.update(frozenset((winner,i)) for i in t if i!=winner)
    return cover
for order in orders:
    edges=active(order)
    sets=[{x for x in edges if x.issubset(s)} for s in combinations(range(6),4)]
    assert (len(edges),max(map(len,sets)),max(len(i|j) for i,j in combinations(sets,2)))==(8,4,8)
assert len(adj)==12
assert all(sum(e.isdisjoint(i) for i in adj)==5 for e in adj)
perms=[o for o in orders if {frozenset(o[i] for i in t) for t in groups}==groups]
assert len(perms)==24
tests=[('012345','45',4),('012435','13',6),('012435','25',2),('013245','02',3),('013254','45',1),('013425','35',2)]
laws=Counter()
for p in perms:
    for o,e,w in tests:
        perm=lambda s: tuple(p[int(i)] for i in s)
        assert frozenset(perm(e)) in active(perm(o))
        laws[perm(o),frozenset(perm(e))]+=w
assert sum(laws.values())==432
@cache
def game(hist):
    if len(hist)==4:
        return sum(w for (o,e),w in laws.items() if e.issubset(hist) and tuple(i for i in o if i in hist)==hist)
    return max(sum(game(hist[:pos]+(i,)+hist[pos:]) for pos in range(len(hist)+1)) for i in range(6) if i not in hist)
assert game(())==180
print('S20 720 orders, each has 8 active edges, at most 4 per panel and a two-panel cover. 24 permutations. Sequential best response',game(()),'/432')
panels=[x for x in product(*([range(4)]*5+[range(6)])) if sum(x)<=12]
strict=[x for x in panels if sum(x)==12 and 1 not in x]
assert (len(panels),len(strict))==(4855,141)
bound=max(sum(F(max(0,i-1),2) for i in x) for x in panels)
assert bound==4
r=F(3,7)*F(4,5)+F(4,7)*F(2,5)
assert r==bound/7==F(4,7)
print('S22',len(strict),'exact without singletons,',len(panels),'relaxed. Certificate upper bound',bound/7,'construction',r)
# S25, a forest for 3 disjoint 3-member groups, a mandatory root in each when measured.
sched=[cnt for cnt in product((0,2,3),repeat=3) if sum(cnt)<=6]
assert len(sched)==20
print('S25',len(sched),'3-group count vectors')
print('S26',sum([191,1554,295,119,243,278]),'reassigned readings')

# S22. Numeric quadrature of the radius-two marginal rewards, using the actual count set.
from math import erfc, sqrt
from scipy.integrate import quad
def E(m):
    if not m: return 0
    def tails(x):
        q=erfc(x/sqrt(2))/2
        return .2*(1-(1-q)**m-q**m)
    return quad(tails,0,10,epsabs=1e-14,epsrel=1e-14)[0]
def ties(table):
    a=[sum(table[k] for k in x) for x in strict]
    return sum(max(a)-y<=1e-10 for y in a)
assert ties([E(i) for i in range(6)])==76
assert ties([max(i-1,0) for i in range(6)])==75
print('S22 independent integration recovered 76 Flexible, 75 Forest optima')
# S25. Direct Bernoulli enumeration for the two patterns.
p=F(3,4)
def loss(vector):
    def expected(x):
        prob=p**sum(x)*(1-p)**(9-sum(x))
        return prob*sum(max(x[3*j:3*j+3])-max(x[3*j:3*j+max(1,k)]) for j,k in enumerate(vector))/3
    return sum(expected(x) for x in product([0,1],repeat=9))
assert [loss(c) for c in [(3,3,0),(2,2,2)]]==[F(5,64),F(3,64)]
print('S25 two nominal losses reproduced by enumeration of 512 score vectors each')
# S16. Exhaust all directed three-product ceilings in {0,1,2} and all root sets.
def dual_cuts(cost):
    residual=cost.copy(); cuts=Counter()
    for _ in range(7):
        # Select any inclusion-minimal source cut with positive incoming capacity.
        for k in [1,2]:
            candidates=[]
            for cluster in combinations(range(3),k):
                incoming=[(i,j) for i,j in residual if i not in cluster and j in cluster]
                width=min(residual[a] for a in incoming)
                if width>0:
                    candidates.append((cluster,incoming,width))
            if candidates: break
        if not candidates: return cuts
        cluster,incoming,width=candidates[0]
        cuts[frozenset(cluster)]+=width
        for a in incoming: residual[a]-=width
    raise ArithmeticError
arcs=list(permutations(range(3),2))
vertices=set(range(3))
roots=[set(s) for k in (1,2,3) for s in combinations(range(3),k)]
def forest(s,cost):
    best=100
    other=vertices-s
    for origins in product(vertices,repeat=len(other)):
        edges=list(zip(origins,other))
        if any(i==j for i,j in edges): continue
        reached=set(s)
        for _ in range(2):
            reached.update(j for i,j in edges if i in reached)
        if reached==vertices:
            best=min(best,sum(cost[arc] for arc in edges))
    return best
for b in product(range(3),repeat=len(arcs)):
    costs=dict(zip(arcs,b))
    lam=dual_cuts(costs)
    for i,j in arcs:
        assert sum(w for cut,w in lam.items() if j in cut and i not in cut)<=costs[i,j]
    for r in roots:
        assert sum(w for cut,w in lam.items() if cut.isdisjoint(r))==forest(r,costs)
print('S16 all 729 ternary three-product directed tables, 5103 root sets')
