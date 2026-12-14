"""Exact local guarantees using integer dynamic programming and deployed group identities."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
import argparse, json, sys

HERE = Path(__file__).resolve().parent
def digits(s):
    return tuple(map(int,s))
def sets(s):
    return tuple(map(digits,s.split()))
# Groups in the three Kelly component shapes outside the isolated/binary condition.
M={4:sets("012 13 23"),5:sets("013 04 124 23"),6:sets("012 035 134 245")}
# Adversary representatives. Each orbit image receives the given integer mass.
TESTS={
 (5,4):[("02341","04",1),("02341","12",1),("03241","13",1),("03421","04",1),("03421","23",1)],
 (6,4):[("012345","45",4),("012435","13",6),("012435","25",2),
        ("013245","02",3),("013254","45",1),("013425","35",2)],
 (6,5):[("013452","12",1),("013452","05",1),("013452","34",1)]}
R={(4,3):Q(1,2),(5,3):Q(1,3),(5,4):Q(3,5),(6,3):Q(1,4),(6,4):Q(5,12),(6,5):Q(2,3)}

def rename(m,p):
    return tuple(sorted(tuple(sorted(p[i] for i in g)) for g in m))

def active(m,order):
    return {tuple(sorted((i,j))) for g in m for j in [max(g,key=order.index)] for i in g if i!=j}

def solve(n,b):
    v=tuple(range(n))
    E=sorted({e for g in M[n] for e in combinations(g,2)})
    panels=list(combinations(v,b))
    edges=[set(combinations(s,2)) for s in panels]
    # Explicit primal lotteries. For (6,4) measure the complement of a uniform edge.
    if b==2:
        support=E
        dual=[1]*len(E)
    elif b==3:
        support={4:sets('012 123'),5:sets('013 014 034 123 124 234'),6:M[6]}[n]
        dual={4:[0,1,0,1,0],5:[0,1,1,0,1,1,1,1],6:[1]*12}[n]
    elif n==6 and b==4:
        support=[tuple(sorted(set(v)-set(e))) for e in E]
    else:
        support=panels
    lower=Q(min(sum(set(e)<=set(s) for s in support) for e in E),len(support))
    assert lower==R.get((n,b),Q(1,len(E)))
    out=dict(products=n,reads=b,common_fraction=str(lower),uniform_panels=[''.join(map(str,s)) for s in support])
    if b<=3:
        upper=Q(max(sum(mass for edge,mass in zip(E,dual) if edge in p) for p in edges),sum(dual))
        assert upper==lower
        out.update(edge_weights=dual,proof='rank reversal')
        return out

    aut=[p for p in permutations(v) if rename(M[n],p)==M[n]]
    tests=Counter()
    for sigma,e,w in TESTS[n,b]:
        for p in aut:
            order=tuple(p[i] for i in digits(sigma))
            pair=tuple(sorted(p[i] for i in digits(e)))
            assert pair in active(M[n],order)
            tests[(order,pair)]+=w
    # The order of past purchases sits in the deterministic policy. Conditional
    # on revealed identities and ranks all past actions are identical on every
    # compatible order; these unnormalized masses therefore need no filtering.
    terminal=Counter()
    for (order,pair),w in tests.items():
        for h in combinations(order,b):
            if set(pair)<=set(h):terminal[h]+=w
    @lru_cache(None)
    def value(h):
        if len(h)==b:return terminal[h]
        return max(sum(value(h[:k]+(i,)+h[k:]) for k in range(len(h)+1))
                   for i in v if i not in h)
    a=value(())
    assert Q(a,sum(tests.values()))==lower
    out.update(automorphisms=len(aut),distinct_tests=len(tests),total_weight=sum(tests.values()),
               optimal_weight=a,rank_states=value.cache_info().currsize,proof='integer rank recursion')
    if (n,b)==(6,4):
        # For any known order the eight active edges can be covered by two
        # panels and no one panel covers more than four active edges.
        for order in permutations(v):
            h=active(M[n],order)
            assert len(h)==8 and max(len(h&p) for p in edges)==4
            assert any(h<=s|t for s,t in combinations(edges,2))
        out.update(clairvoyant_orders=720,clairvoyant_fraction="1/2")
    return out

def inventory():
    sys.path.insert(0,str(HERE.parents[2]/'scripts'))
    from multicentre_lock import bank_data
    df=bank_data()
    result={}
    for source,d in df.groupby('source'):
        groups=list(d.groupby('group_id').variant_id.agg(tuple))
        components=[]
        for g in groups:
            c=set(g)
            for old in components[:]:
                if old & c:
                    c|=old
                    components.remove(old)
            components.append(c)
        extra=[]
        for c in components:
            menus=[g for g in groups if g[0] in c]
            occ=Counter(i for g in menus for i in g)
            if not any(occ[i]>1 for g in menus if len(g)>2 for i in g):continue
            names=sorted(c)
            g=tuple(tuple(names.index(i) for i in t) for t in menus)
            match=next(p for p in permutations(range(len(c))) if rename(g,p)==M[len(c)])
            extra.append(dict(products_in_canonical_order=[names[match.index(i)] for i in range(len(c))]))
        result[source]=dict(components=len(components),menus=len(groups),outside=extra)
    assert [v['components'] for v in result.values()]==[528,317]
    assert not result['2020_Townsend']['outside']
    assert Counter(len(t['products_in_canonical_order']) for t in result['2021_Kelly']['outside'])=={4:11,5:3,6:1}
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path)
    p.add_argument('--inventory',action='store_true',help='Also reconstruct component identities from the full checkout')
    args=p.parse_args()
    output={'certificates':[solve(n,b) for n in M for b in range(2,n)]}
    if args.inventory:output['archive']=inventory()
    for row in output['certificates']:
        print(row['products'],row['reads'],row['common_fraction'],row.get('optimal_weight'),row.get('total_weight'))
    if args.out:args.out.write_text(json.dumps(output,sort_keys=True,indent=2)+'\n')
    else:
        archived=json.loads((HERE/'results.json').read_text())
        assert all(d==archived[k] for k,d in output.items())
        print('Matched archive:',sorted(output))
