"""Independent standard-library verification of all twelve primary comparisons.

Enumerate the core of every choice (menus contributing at least two reads).
Count all extensions by single observations among previously untouched menus.
"""
import argparse
import csv
from decimal import Decimal
from functools import lru_cache
from itertools import combinations
import json
from math import comb, sqrt
from pathlib import Path

ARCH=Path(__file__).resolve().parents[1]/'results/value/formula'


def table(p):
    with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))


@lru_cache(None)
def extensions(two,three,k):
    # Pick i untouched binary menus, k-i untouched ternaries, one product each.
    return sum(comb(two,i)*2**i*comb(three,k-i)*3**(k-i) for i in range(k+1))


def check(a):
    data=table(a.archive/'frozen/manifest.csv')
    vals={r['pair_id']:round(Decimal(r['y'])*10**9) for r in table(a.outcomes)}
    sources=sorted(set(r['source'] for r in data))
    catalogs=[]
    for sid,s in enumerate(sources):
        source=[r for r in data if r['source']==s]
        menus=sorted(set(r['group_id'] for r in source))
        for m in menus:
            x=[r for r in source if r['group_id']==m]
            ids=[r['pair_id'] for r in x]
            scores=[float(r['kernel']) for r in x]
            active=[i for i,v in enumerate(scores) if v>=max(scores)-1.e-7]
            share=180//(len(menus)*len(active))
            assert len(menus)*len(active)*share==180
            y=[vals[q] for q in ids]
            subsets=[]
            for k in [0,*range(2,len(y)+1)]:
                for t in combinations(range(len(y)),k):
                    final=[(max(y[j] for j in t) if i in t else y[i]) for i in active]
                    loss=share*sum(max(y)-v for v in final)
                    hit=share*sum(max(y)-v<=100 for v in final)
                    subsets.append((k,loss,hit))
            catalogs.append((sid,len(ids),subsets))
    assert len(catalogs)==16 and len(sources)==6
    baseline=sum(row[2][0][1] for row in catalogs)
    verified=0;maxerr=0.;core_count=0
    primary=table(a.results/'primary.csv')
    for r in primary:
        unrestricted=r['law']=='all'
        pooled=r['scope']=='pooled'
        target=round(Decimal(r['plan_regret'])*1080*10**9)
        alloc=list(map(int,r['allocation'].split()))
        assert sum(alloc)==int(r['spent'])==int(r['random_k'])
        available=alloc.copy()
        two=[0]*len(available);three=two.copy()
        summary=[0]*11

        def visit(pos,loss,hit):
            nonlocal core_count
            if pos==len(catalogs):
                extra=sum(available)
                if extra and not unrestricted:return
                n=1
                for j,k in enumerate(available):
                    n*=extensions(two[j],three[j],k)
                if not n:return
                core_count+=1
                summary[0]+=n
                summary[1]+=n*loss
                summary[2]+=n*hit
                summary[3]+=n*loss*loss
                summary[4]+=n*hit*hit
                summary[5]+=n*(loss<target)
                summary[6]+=n*(loss==target)
                summary[7]+=n*extra
                summary[8]+=n*(loss<baseline)
                return
            s,m,entries=catalogs[pos]
            j=0 if pooled else s
            empty=two if m==2 else three
            for k,d,h in entries:
                if k>available[j]:continue
                available[j]-=k
                if k==0:empty[j]+=1
                visit(pos+1,loss+d,hit+h)
                if k==0:empty[j]-=1
                available[j]+=k

        visit(0,0,0)
        n,g,h,q,t,w,l,e,b=summary[:9]
        assert n==int(r['sets']) and w==int(r['random_better_sets']) and l==int(r['tied_sets'])
        expected=dict(regret=g/(n*1080*10**9),hit=h/(1080*n),random_better=w/n,tied=l/n,
                      allocation_sd_regret=sqrt(n*q-g*g)/(n*1080*10**9),
                      allocation_sd_hit=sqrt(n*t-h*h)/(n*1080),
                      mean_singletons=e/n,strict_improvement=b/n,
                      gain=(baseline*n-g)/(n*1080*10**9))
        maxerr=max(maxerr,max(abs(float(r[k])-v) for k,v in expected.items()))
        verified+=1
    assert verified==12 and maxerr<1.e-12
    answer=dict(verified_primary_rows=verified,maximum_abs_error=maxerr,
                weighted_core_visits=core_count,exact_integer_counts=True)
    print(answer)
    a.out.write_text(json.dumps(answer,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--archive',type=Path,default=ARCH)
    p.add_argument('--outcomes',type=Path,required=True)
    p.add_argument('--results',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    if not __debug__:raise RuntimeError('Enable assertions')
    check(p.parse_args())
