"""Independent raw-table replay for batch purchases. No batch policy code imported."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from functools import lru_cache
import json
import math
from pathlib import Path
import numpy as np
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix
from rdkit import rdBase
from threadpoolctl import threadpool_limits
from replicate_multicentre import reconstruct, gram, ROOT, table
from check_free_prior import nh


def read():
    active={r['pair_id'] for r in table(ROOT/'results/model/series_sensitivity/out_of_series_predictions.csv')
            if r['model']=='chem_site'}
    raw=[r for r in table(ROOT/'results/pairs/edits.csv') if r['pair_id'] in active
         and r['source'] in ('2020_Townsend','2021_Kelly')]
    count=Counter(r['group_id'] for r in raw)
    rows=[r for r in raw if count[r['group_id']]>=2]
    structures,labels=reconstruct({},set(r['pair_id'] for r in rows))
    assert len(rows)==2336
    by={}
    for source in sorted({r['source'] for r in rows}):
        r=sorted((z for z in rows if z['source']==source),key=lambda z:z['pair_id'])
        keys=[z['pair_id'] for z in r]
        menu=defaultdict(list)
        for i,z in enumerate(r):menu[z['group_id']].append(i)
        x=np.array([nh(structures[k]) for k in keys],float)
        y=np.array([labels[k] for k in keys])
        k=gram([structures[v] for v in keys])
        samples=[]
        a=np.column_stack([x,y])
        for ids in menu.values():
            a[ids]-=a[ids].mean(axis=0)
            if len(ids)==2:
                u,v=ids
                samples.append((y[u]-y[v])**2/(k[u,u]+k[v,v]-2*k[u,v]+.25))
        a=np.vstack([a,np.eye(3,4)*math.sqrt(1.5)])
        w=np.linalg.lstsq(a[:,:3],a[:,3],rcond=None)[0]
        by[source]=(r,list(menu.values()),x,y,k,w,float(np.sqrt(np.mean(samples))))
    return by


def check(source,folder,q,donor):
    meta,menus,x,y,k,_,_=q
    w,sigma=donor[-2:]
    u=x@w
    products=[r['variant_id'] for r in meta]
    where={v:i for i,v in enumerate(sorted(set(products)))}
    size=len(where)
    index=[where[v] for v in products]
    p=np.zeros(len(meta))
    for g in menus:
        top=max(u[i] for i in g)
        best=[i for i in g if top-u[i]<=1e-7]
        p[best]=1./len(best)

    @lru_cache(None)
    def benefit(i,j):
        if i==j:return 0.
        m=u[j]-u[i]
        sd=sigma*math.sqrt(.25+k[i,i]+k[j,j]-2*k[i,j])
        t=m/sd
        return m*.5*math.erfc(-t/math.sqrt(2))+sd*math.exp(-.5*t*t)/math.sqrt(2*math.pi)

    bounds=np.zeros(1)
    covers=np.zeros(1)
    graph=np.zeros((len(menus),size),int)
    for t,g in enumerate(menus):
        for i in g:graph[t,index[i]]=1
    n,component=connected_components(csr_matrix(graph).T@csr_matrix(graph))
    for c in range(n):
        v=np.flatnonzero(component==c)
        associated=[menus[i] for i in np.flatnonzero(graph[:,v].any(axis=1))]
        d=len(v)
        new_b=np.zeros(len(bounds)+d)
        new_c=new_b.copy()
        for bits in range(2**d):
            bought={v[j] for j in range(d) if bits>>j&1}
            completed=0
            value=0.
            for g in associated:
                paid=[i for i in g if index[i] in bought]
                completed+=int(len(paid)==len(g))
                value+=sum(p[i]*max(benefit(i,j) for j in paid) for i in paid)
            sl=slice(len(bought),len(bought)+len(bounds))
            new_b[sl]=np.maximum(new_b[sl],bounds+value)
            new_c[sl]=np.maximum(new_c[sl],covers+completed)
        bounds,covers=new_b,new_c

    base={(r['budget'],r['policy']):r for r in table(folder/'curves.csv') if r['source']==source}
    curves={(r['budget'],r['policy']):r for r in table(folder/'partial_curves.csv') if r['source']==source}
    err=[]
    for key,z in base.items():
        err.append(abs(float(curves[key]['regret_full_only'])-float(z['regret'])))
    audit=json.loads((folder/'partial_audit.json').read_text())[source]
    err.append(abs(sigma-audit['scale']))
    for row in json.loads((folder/'partial_orders.json').read_text()):
        if row['source']!=source:continue
        cap=row['cap']
        b=row['budget']
        n1,n2=map(int,b.split('/'))
        assert cap==size*n1//n2
        got=curves[b,'partial_bound']
        selected=set(row['products'])
        assert len(selected)==len(row['products'])==float(got['spent'])<=cap and selected<=where.keys()
        assert float(base[b,'coverage']['menus_resolved'])==covers[cap]
        results=[]
        for g in menus:
            before=p[g]@y[g]
            current=p[g].copy()
            paid=[j for j,i in enumerate(g) if products[i] in selected]
            if paid:
                mass=current[paid].sum()
                current[paid]=0.
                peak=max(y[g[j]] for j in paid)
                tied=[j for j in paid if y[g[j]]==peak]
                current[tied]=mass/len(tied)
            assert abs(current.sum()-1)<1e-12 and min(current)>=0
            after=current@y[g]
            assert after>=before-1e-12
            value=sum(p[g[i]]*max(benefit(g[i],g[j]) for j in paid) for i in paid)
            results.append([max(y[g])-after,after-before,current@(max(y[g])-y[g]<=1e-7),value])
        score,delta,hit,amount=np.mean(results,axis=0)
        err.extend([abs(amount-row['mean_bound']),abs(amount-bounds[cap]/len(menus)),
                    abs(score-float(got['regret'])),abs(delta-float(got['gain'])),abs(hit-float(got['hit']))])
    assert len(base)==81 and len(curves)==90 and len(err)==127 and max(err)<1e-10
    return dict(max_absolute_error=float(max(err)),batches=9,coverage_optima=9,partial_optima=9,
                individual_decisions=9*len(menus),whole_menu_comparisons=len(base))


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--source',required=True,type=Path)
    parser.add_argument('--out',required=True,type=Path)
    args=parser.parse_args()
    if not __debug__:raise RuntimeError('enable assertions')
    with rdBase.BlockLogs(),threadpool_limits(1):
        by=read()
        report={s:check(s,args.source,q,by[next(iter(set(by)-{s}))]) for s,q in by.items()}
    text=json.dumps(report,indent=2)
    print(text)
    args.out.write_text(text+'\n')
