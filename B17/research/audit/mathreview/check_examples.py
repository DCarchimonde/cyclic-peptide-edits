"""Exact checks of the finite mathematical examples in S20 and S38."""
from itertools import permutations,combinations,product
from functools import lru_cache
from fractions import Fraction as Fr
V=tuple(range(6))
groups={frozenset(map(int,g)) for g in ('012','035','134','245')}
edges={frozenset(e) for g in groups for e in combinations(g,2)}
sym=[p for p in permutations(V) if {frozenset(p[i] for i in g) for g in groups}==groups]
assert len(edges)==12 and len(sym)==24
for e in edges:assert sum(not e.intersection(x) for x in edges)==5
def active(order):
    return {frozenset((k,max(g,key=order.index))) for g in groups for k in g if k!=max(g,key=order.index)}
panels=[set(p) for p in combinations(V,4)]
for order in permutations(V):
    a=active(order)
    inside=[{e for e in a if e<=p} for p in panels]
    assert len(a)==8 and max(map(len,inside))==4 and any(i|j==a for i,j in combinations(inside,2))
mix=[]
for order,e,w in [('012345','45',4),('012435','13',6),('012435','25',2),('013245','02',3),('013254','45',1),('013425','35',2)]:
    for p in sym:
        seq=tuple(p[int(i)] for i in order)
        test=frozenset(p[int(i)] for i in e)
        assert test in active(seq)
        mix.append((seq,test,w))
@lru_cache(None)
def value(h):
    if len(h)==4:
        return sum(w for s,e,w in mix if e<=set(h) and tuple(x for x in s if x in h)==h)
    return max(sum(value(h[:j]+(x,)+h[j:]) for j in range(len(h)+1)) for x in V if x not in h)
t=sum(w for s,e,w in mix)
assert value(())==180 and t==432
print('S20. Orders 720, edge count',len(edges),'symmetry count',len(sym),'root',value(()),'total',t,'price',Fr(value(()),t))
# S38. Pure lists and randomized mixtures in exact rational arithmetic.
scores=[(0,4,-5,-5)]*2+[(0,-3,3,-5)]*3+[(0,-3,-5,15)]
def gain(h,a,b,c):
    def f(x):return (h if x>0 else 0)+a*min(x,3)+b*max(0,min(1,x-3))+c*max(0,x-4)
    def L(i):return Fr(sum(f(max(s)-max(s[0],s[i])) for s in scores),6)
    return tuple(L(1)-L(i) for i in range(1,4))
pay=[gain(*z) for z in product((0,1),(1,3),(1,3),(1,3))]
pure=tuple(map(min,zip(*pay)))
lower=min((u+v)/2 for _,u,v in pay)
upper=max(gain(0,Fr(7,3),3,1))
assert pure==(0,Fr(-1,2),Fr(-1,3)) and lower==upper==Fr(1,6)
print('S38. Pure minima',*pure,'mixture lower bound',lower,'dual upper bound',upper)
