"""Arithmetic audit of shared-product certificates using only the Python standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import json,csv,math
from pathlib import Path
import argparse

def verify(base):
    rows=json.loads((base/'team_certificates.json').read_text())
    stats=list(csv.DictReader((base/'team_solutions.csv').open()))
    assert len(rows)==len(stats)==192
    checks=0
    for r,t in zip(rows,stats):
        assert (r['scope'],r['team'],r['cap'])==(t['scope'],t['team'],int(t['cap']))
        edges={tuple(sorted(p)) for g in r['menus'] for p in combinations(g,2)}
        u={x for e in edges for x in e}
        assert len(u)==int(t['products']) and len(edges)==int(t['edges'])
        law=[(set(s),F(z)) for s,z in r['law']]
        dual={(x,y):F(z) for x,y,z in r['dual']}
        assert min(dual.values())>0 and set(dual)<=edges and sum(dual.values())==1
        assert sum(w for _,w in law)==1 and all(s<=u and len(s)<=r['cap'] and w>0 for s,w in law)
        worst=min(sum(w for s,w in law if set(e)<=s) for e in edges)
        assert worst==F(r['rho'])==F(t['fraction'])
        # Exhaustive upper witness on every subset of each distinct dual support.
        # Decompose only along positive dual edges, independently of source menus.
        comp=[]
        for x,y in dual:
            part={x,y}
            for old in list(comp):
                if old&part:
                    comp.remove(old)
                    part|=old
            comp.append(part)
        M=math.lcm(*(w.denominator for w in dual.values()))
        reachable={(0,0)}
        for block in comp:
            local=set()
            for k in range(len(block)+1):
                for ss in combinations(block,k):
                    score=sum(int(dual.get(tuple(sorted(e)),0)*M) for e in combinations(ss,2))
                    local.add((k,score))
                    checks+=1
            reachable={(b+k,v+w) for b,v in reachable for k,w in local if b+k<=r['cap']}
        assert F(max(w for k,w in reachable),M)==worst
    laws=json.loads((base/'component_laws.json').read_text())
    big=list(csv.DictReader((base/'development.csv').open()))
    assert len(big)==18
    for t in big:
        r=[z for z in laws if z['source']==t['source'] and z['cap']==int(t['cap'])]
        assert sum(F(q['probability']) for q in r)==1
        n={int(k):v for k,v in r[0]['sizes'].items()}
        assert sum(m*v for m,v in n.items())==int(t['n'])
        for q in r:
            assert q['sizes']==r[0]['sizes'] and F(q['probability'])>0
            assert sum(m*v for m,v in enumerate(q['counts'],2))==q['cap']
            assert all(0<=v<=n.get(m,0) for m,v in enumerate(q['counts'],2))
        for m,v in n.items():
            assert sum(F(q['probability'])*q['counts'][m-2] for q in r)==v*F(t['fraction'])
        assert abs(float(t['regret'])-float(t['baseline'])*(1-float(t['rho'])))<1e-11
    print('SHARED_BUDGET_VERIFIED',len(rows),'exact games,',checks,'local subsets,',len(big),'component laws')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    a=argparse.ArgumentParser()
    a.add_argument('--base',default=Path(__file__).resolve().parents[1]/'results/closure/overlap',type=Path)
    verify(a.parse_args().base)
