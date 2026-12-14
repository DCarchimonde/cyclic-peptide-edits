"""Check adaptive bounds on the corrected inventory and finite rank examples.
Python >=3.9, standard library only. No empirical labels or model scores used.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import lcm
from pathlib import Path
import argparse
import csv
import json

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / 'results/closure'
def mode(groups, k):
    vertices = set().union(*groups)
    if len(vertices) <= k:
        return 'all_affordable'
    if k <= 2:
        return 'at_most_two'
    incidence = Counter(i for g in groups for i in g)
    assert all(incidence[i] == 1 for g in groups if len(g) > 2 for i in g)
    return 'binary_plus_isolated'

def inventory():
    with (SOURCE/'strict_pricing/inputs/slots.csv').open(encoding='utf8', newline='') as f:
        rows = list(csv.DictReader(f))
    hours = defaultdict(set)
    for r in rows:
        hours[r['group_id']].add(r['ly_hours'])
    out = defaultdict(lambda: defaultdict(set))
    products = set()
    for r in rows:
        if len(hours[r['group_id']]) != 1:
            continue
        key = r['source'], r['variant']
        out[r['cluster']][r['group_id']].add(key)
        products.add(key)
    assert len(out)==8 and len(products)==42 and sum(map(len,out.values()))==21
    return out

def shape(menus):
    # Necessary size and degree checks before exact incidence matching.
    return sorted(map(len,menus)),sorted(Counter(i for g in menus for i in g).values())

def equivalent(left,right):
    # An isomorphism of menus induces equal multisets of product incidence columns.
    if shape(left)!=shape(right):
        return False
    def cols(ms):
        return Counter(tuple(j for j,g in enumerate(ms) if i in g) for i in set.union(*ms))
    a = cols(left)
    def step(prefix, available):
        if not available:
            return cols(prefix)==a
        u = left[len(prefix)]
        return any(step(prefix+[right[j]], available-{j}) for j in available
                   if len(right[j])==len(u)
                   and all(len(u & left[i])==len(g & right[j]) for i,g in enumerate(prefix)))
    return step([],set(range(len(right))))

def archive():
    games = json.loads((SOURCE/'overlap/team_certificates.json').read_text(encoding='utf8'))
    truth = inventory()
    rows = []
    for x in games:
        if x['scope']!='time_screen':
            continue
        groups = [set(g) for g in x['menus']]
        team=x['team']
        assert equivalent(list(truth[team].values()), groups)
        cap=x['cap']
        mode_name=mode(groups,cap)
        V=sorted(set.union(*groups))
        edges={tuple(sorted(e)) for g in groups for e in combinations(g,2)}
        law=[(frozenset(s),F(p)) for s,p in x['law']]
        assert all(s<=set(V) and len(s)<=cap and p>0 for s,p in law)
        assert sum(p for s,p in law)==1
        lo=min(sum(p for s,p in law if u in s and v in s) for u,v in edges)
        dual={(i,j):F(p) for i,j,p in x['dual']}
        assert set(dual)<=edges and sum(dual.values())==1 and min(dual.values())>0
        den=lcm(*(p.denominator for p in dual.values()))
        bits=[((1<<V.index(i)) | (1<<V.index(j)),int(den*p)) for (i,j),p in dual.items()]
        # Every affordable subset is contained in at least one maximum-size
        # panel. The dual weights are nonnegative, so exhaustive pricing is exact.
        best=0
        count=0
        for s in combinations(range(len(V)),min(cap,len(V))):
            q=sum(1<<i for i in s)
            best=max(best,sum(w for mask,w in bits if q&mask==mask))
            count+=1
        assert lo==F(best,den)==F(x['rho'])
        rows.append((team,cap,len(V),len(groups),len(edges),mode_name,count,str(lo)))
    assert set((z[0],z[1]) for z in rows)==set(product(truth, range(2,17,2))) and len(rows)==64
    return rows

def all_rank_trees():
    # Five alternatives, at most four reads. Extending to exactly four
    # cannot hurt. First pair, then two contingent choices. For each of the
    # two possible first orders choose one of three unseen items and, for
    # each of its three ranks, one of the final two unseen items.
    v=tuple(range(5))
    orders=list(permutations(v))
    count=0
    for pair in combinations(v,2):
        rem=tuple(i for i in v if i not in pair)
        opts=list(product(rem, product(range(2), repeat=3)))
        for tree in product(opts,repeat=2):
            hits=0
            for ranks in orders:
                i,j=pair
                k,choice=tree[int(ranks[i]<ranks[j])]
                options=[s for s in rem if s!=k]
                l=options[choice[int(ranks[i]<ranks[k])+int(ranks[j]<ranks[k])]]
                if max(ranks[i],ranks[j],ranks[k],ranks[l])==4:
                    hits+=3
            assert F(hits,len(orders)*4)==F(3,5)
            count+=1
    assert count==5760
    return count, count*len(orders)

def stopping_test():
    # A ternary menu and a binary decision. Read two in the ternary,
    # then complete that menu or read the binary pair. The cost cap is 4.
    # Check every deterministic stop map after the first two ranks.
    paths=0
    for first in combinations(range(3),2):
        for rules in product(range(3),repeat=2):
            actual=weighted=0
            for rank in permutations(range(3)):
                i,j=first
                rule=rules[int(rank[i]<rank[j])]
                k=3 if rule==1 else 2
                actual+=(k-1)*int(k==3 or 2 in [rank[i],rank[j]])
                weighted+=F(k*(k-1),3)
                paths+=1
            assert actual==weighted
    return paths

def main(dest):
    if not __debug__:
        raise RuntimeError('Run without -O')
    rows=archive()
    trees,paths=all_rank_trees()
    stopping=stopping_test()
    result={
        'scope':'time_screen', 'games':len(rows), 'modes':dict(Counter(r[-3] for r in rows)),
        'maximal_panels_priced':sum(r[-2] for r in rows),
        'five_option_trees':trees, 'five_option_paths':paths, 'stopping_paths':stopping
    }
    dest.mkdir(exist_ok=True,parents=True)
    with (dest/'adaptive_bounds.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('team cap products groups edges justification maximal_panels exact_fraction'.split())
        w.writerows(rows)
    (dest/'checks.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n',encoding='utf8')
    print(json.dumps(result,sort_keys=True))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,default=HERE)
    main(p.parse_args().out)
