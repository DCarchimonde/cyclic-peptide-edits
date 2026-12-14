"""Exact hard-budget pair coverage for overlapping menus. See SHARED_BUDGET.md."""
from collections import Counter, defaultdict
from itertools import combinations, chain
from fractions import Fraction as F
from functools import lru_cache
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from threadpoolctl import threadpool_limits
from balanced_panels import balanced_law, moments, draw
from protected_sensitivity import load, NUMERIC, ARCHIVE, b
import batch_scale as batch

def graph(menus):
    edges=sorted({e for m in menus for e in combinations(sorted(set(m)),2)})
    adj=defaultdict(set)
    for u,v in edges:
        adj[u].add(v);adj[v].add(u)
    left=set(adj)
    blocks=[]
    while left:
        found={min(left)}
        while True:
            nxt=found.union(*(adj[u] for u in found))
            if found==nxt:break
            found=nxt
        left-=found
        blocks.append(tuple(sorted(found)))
    assert set(adj)==set(chain.from_iterable(menus))
    return edges,blocks

def best_weights(blocks,edges,costs,cap,w):
    """Exact rational separation by multiple choice knapsack."""
    dp={0:(F(0),())}
    for block in blocks:
        local={}
        for r in range(len(block)+1):
            for s in combinations(block,r):
                price=sum(costs[i] for i in s)
                if price>cap:continue
                val=sum((z for (i,j),z in zip(edges,w) if i in s and j in s),F(0))
                if price not in local or val>local[price][0]:local[price]=val,s
        nxt={}
        for used,(val,t) in sorted(dp.items()):
            for cost,(bonus,s) in sorted(local.items()):
                k=used+cost
                if k<=cap and (k not in nxt or val+bonus>nxt[k][0]):nxt[k]=(val+bonus,t+s)
        dp=nxt
    return max(dp.values(),key=lambda x:x[0])

def solve(menus,costs,cap):
    edges,blocks=graph(menus)
    assert edges and all(v>0 for v in costs.values()) and cap>=0
    cols=[()]
    while True:
        A=np.array([[float(u in s and v in s) for s in cols] for u,v in edges])
        m,n=A.shape
        sol=linprog(np.r_[np.zeros(n),-1.],A_ub=np.column_stack((-A,np.ones(m))),
            b_ub=np.zeros(m),A_eq=[np.r_[np.ones(n),0]],b_eq=[1],bounds=(0,None),method='highs')
        assert sol.success
        rat=lambda x:F(float(x)).limit_denominator(10**6)
        pi=[rat(x) for x in sol.x[:-1]]
        dual=[rat(-x) for x in sol.ineqlin.marginals]
        rho=rat(sol.x[-1])
        assert sum(pi)==sum(dual)==1 and min(pi+dual)>=0
        attained=[sum(z for s,z in zip(cols,pi) if u in s and v in s) for u,v in edges]
        assert min(attained)==rho
        upper,s=best_weights(blocks,edges,costs,cap,dual)
        if upper==rho:
            law={s:z for s,z in zip(cols,pi) if z}
            assert all(sum(costs[i] for i in s)<=cap for s in law)
            return rho,law,dict(zip(edges,dual))
        assert upper>rho and s not in cols
        cols.append(s)

def evaluate(frame,law):
    init=gain=hit=0.
    for _,m in frame.groupby('group_id'):
        row=m.iloc[0]
        src=frame[frame.source==row.source]
        w=1/(frame.source.nunique()*src.backbone.nunique()*src[src.backbone==row.backbone].group_id.nunique())
        p=b.probs(m.mu.to_numpy())
        ids=m['product'].to_numpy()
        y=m.ticks.to_numpy()
        g=(y.max()-y)/100
        init+=w*p@g
        for s,z in law.items():
            seen=np.isin(ids,s)
            q=p.copy()
            if seen.any():
                top=seen&(y==np.max(y[seen]))
                q[seen]=0
                q[top]=p[seen].sum()/top.sum()
            gain+=float(z)*w*(p-q)@g
            hit+=float(z)*w*q@(g==0)
    return init,gain,hit

def small_cases():
    checks=0
    rng=np.random.default_rng(155)
    for n in range(2,8):
        for trial in range(6):
            menus=[(j,j+1) for j in range(n-1)]
            if trial%2:menus.append(tuple(sorted(rng.choice(n,min(n,3),replace=False))))
            costs={i:int(rng.integers(1,4)) for i in range(n)}
            cap=int(rng.integers(1,sum(costs.values())+1))
            rho,law,dual=solve(menus,costs,cap)
            brute=max(sum(v for (i,j),v in dual.items() if i in s and j in s)
                      for r in range(n+1) for s in combinations(range(n),r) if sum(costs[x] for x in s)<=cap)
            assert rho==brute and rho<=F(cap,sum(costs.values()))
            checks+=1
    return checks

def archived():
    f,c,t,_=load(NUMERIC)
    rows=[];certs=[]
    for scope,exclude in [('original',[]),('time_screen',['14c','14d','18c','18d']),('drop_ly',list(f[f.source=='2024_Ly'].name))]:
        data=f[~((f.source=='2024_Ly')&f.name.isin(exclude))]
        for name,g in data.groupby('cluster'):
            menus=[x['product'].tolist() for _,x in g.groupby('group_id')]
            edges,blocks=graph(menus)
            costs={int(i):1 for i in g['product'].unique()}
            n=len(costs)
            for cap in range(2,17,2):
                rho,law,dual=solve(menus,costs,cap)
                init,gain,hit=evaluate(g,law)
                assert gain+1.e-12>=float(rho)*init and rho<=min(F(cap,n),1)
                if rho==F(cap,n):
                    assert all(len(set(s)&set(h)) in (0,len(h)) for s in law for h in blocks)
                key=dict(scope=scope,team=name,cap=cap)
                certs.append(dict(**key,menus=menus,law=[[list(s),str(z)] for s,z in law.items()],
                    dual=[[int(i),int(j),str(z)] for (i,j),z in dual.items() if z],rho=str(rho)))
                rows.append(dict(**key,products=n,groups=len(menus),edges=len(edges),components=len(blocks),
                    upper=min(1.,cap/n),rho=float(rho),fraction=str(rho),support=len(law),
                    spend=sum(len(s)*float(z) for s,z in law.items()),prior=init,
                    gain=gain,regret=init-gain,hit=hit))
    return rows,certs

def development():
    data=batch.data()
    reference=pd.read_csv(ARCHIVE/'value/scale/partial_curves.csv')
    scores=[]; laws=[]
    for name,sub in data.groupby('source'):
        q=sub.reset_index(drop=True)
        d=data[data.source!=name].reset_index(drop=True)
        groups,p,_,_=batch.summarize(q,batch.prior(d,batch.observed(d),q))
        labels=batch.observed(q)
        loss,hit=batch.regret(groups,labels,p)
        sets=[tuple(q.variant_id.values[g]) for g in groups]
        edges,blocks=graph(sets)
        n=q.variant_id.nunique()
        assert n==sum(map(len,blocks))
        size=Counter(map(len,blocks))
        where={i:j for j,block in enumerate(blocks) for i in block}
        gains=np.zeros(len(blocks))
        for group,z in zip(sets,loss):
            assert len({where[i] for i in group})==1
            gains[where[group[0]]]+=z/len(groups)
        levels=defaultdict(list)
        for h,z in zip(blocks,gains):levels[len(h)].append(z)
        for r in reference[(reference.source==name)&(reference.policy=='partial_bound')].itertuples():
            rho=F(r.cap,n)
            law=balanced_law(size,r.cap)
            for z,w in law.items():
                laws.append(dict(source=name,cap=r.cap,sizes=dict(size),counts=list(z),probability=str(w)))
            for seed in range(12):
                s=set(draw(blocks,law,seed))
                assert len(s)==r.cap and all(len(set(h)&s) in (0,len(h)) for h in blocks)
            mean,sd=moments(law,levels)
            assert abs(mean-float(rho)*loss.mean())<1.e-12 and abs(loss.mean()-r.gain-r.regret)<1.e-10
            scores.append(dict(source=name,budget=r.budget,cap=r.cap,n=n,groups=len(groups),components=len(blocks),
                edges=len(edges),fraction=str(rho),rho=float(rho),baseline=loss.mean(),regret=loss.mean()-mean,
                design_sd=sd,hit=hit.mean()+float(rho)*(1-hit.mean()),partial_bound=r.regret,partial_spent=r.spent))
    return scores,laws

def main(out):
    n=small_cases()
    r,c=archived()
    t,l=development()
    out.mkdir(parents=True,exist_ok=True)
    for key,z in [('team_solutions',r),('development',t)]:
        pd.DataFrame(z).to_csv(out/(key+'.csv'),index=False,float_format='%.13g')
    for key,z in [('team_certificates',c),('component_laws',l)]:
        (out/(key+'.json')).write_text(json.dumps(z,indent=1)+'\n')
    info=dict(small_weighted_games=n,team_games=len(c),exact_component_laws=len(t),component_draws=12*len(t))
    (out/'overlap_checks.json').write_text(json.dumps(info,indent=2)+'\n')
    print(info)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    a=argparse.ArgumentParser()
    a.add_argument('--out',type=Path,required=True)
    with threadpool_limits(1):main(a.parse_args().out)
