"""Exact fixed-read accounting and a prior-dependent one-group experiment.
Run python -B synthesis/geometry/geometry.py --out runs/geometry from B_PAMPA.
"""
from pathlib import Path
from itertools import combinations
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from decimal import Decimal
import json,sys,argparse,hashlib
import pandas as pd
import numpy as np
from scipy.optimize import linprog
from rdkit import rdBase
from threadpoolctl import threadpool_limits
BASE=Path(__file__).resolve().parents[2]
OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE/'scripts'))
import batch_scale as B
import macro_inventory as MI
from macro_score import check

@lru_cache(None)
def design(k,t,m):
    """Maximize minimum class pair inclusion, support at most two counts."""
    assert 1<=t<=k and 2<=m<=k
    pts={}
    for a in range(max(m-k+t,0),min(t,m)+1):
        w=[]
        if t>=2:w.append(F(a*(a-1),t*(t-1)))
        if t<k:w.append(F(a*(m-a),t*(k-t)))
        pts[a]=(w[0],w[-1])
    choices=[(min(v),((a,F(1)),)) for a,v in pts.items()]
    for i,j in combinations(pts,2):
        x,y=pts[i];u,v=pts[j]
        if (x-y)*(u-v)>=0: continue
        p=(u-v)/(u-v-x+y)
        assert 0<p<1 and p*x+(1-p)*u==p*y+(1-p)*v
        choices.append((p*x+(1-p)*u,((i,p),(j,1-p))))
    r,law=max(choices)
    if t==1:assert r==F(m-1,k-1)
    if t==k:assert r==F(m*(m-1),k*(k-1))
    return r,law

def full_lp(k,t,m):
    # Exhaust upper sets for binary response tables. All response levels follow by slicing.
    panels=np.array([[i in v for i in range(k)] for v in combinations(range(k),m)],dtype=float)
    high=((np.arange(1,2**k-1)[:,None]>>np.arange(k))&1).astype(float)
    donors=(1-high)*(np.arange(k)<t)
    keep=donors.sum(axis=1)>0
    mat=(donors[keep]@panels.T)*((high[keep]@panels.T)>0)/donors[keep].sum(axis=1,keepdims=True)
    n=len(panels)
    res=linprog(np.r_[np.zeros(n),-1.],A_ub=np.c_[-mat,np.ones(len(mat))],b_ub=np.zeros(len(mat)),
                A_eq=np.r_[np.ones(n),0.][None,:],b_eq=[1],method='highs')
    assert res.success
    return -res.fun,len(mat)

def check_laws(out):
    tests=[]
    for k in range(2,10):
        for m in range(2,k+1):
            for t in range(1,k+1):
                r,law=design(k,t,m)
                optim,cuts=full_lp(k,t,m)
                assert abs(float(r)-optim)<1.e-9
                tests.append(dict(size=k,leaders=t,reads=m,rho=str(r),lp=optim,cuts=cuts,
                                  distribution=' '.join(f'{a}:{w}' for a,w in law)))
    save(out,'laws',tests)
    return len(tests),sum(x['cuts'] for x in tests)

def uniform_gain(y,p,n,m):
    # Layer-cake integral. A lower candidate must be read with >=1 higher candidate.
    if m<2:return 0.
    o=np.argsort(y); h=np.arange(len(y)-1,0,-1)
    factor=[m/n*(1.-comb(n-1-int(v),m-1)/comb(n-1,m-1)) for v in h]
    return float(np.dot(np.diff(y[o])*np.cumsum(p[o])[:-1],factor))

def regret(y,p,mask):
    if sum(mask)<2: return float((max(y)-y)@p)
    return max(y)-float(y[~mask]@p[~mask]+max(y[mask])*sum(p[mask]))

def pair_replay(y,p,scores):
    """Matched two-read question within one group. Integrate score ties exactly."""
    k=len(y); aux=np.flatnonzero(p>0); t=len(aux)
    assert k>=3 and np.allclose(p[aux],1/t)
    rho,law=design(k,t,2)
    pairs=list(combinations(range(k),2))
    funded=[z for z in pairs if p[list(z)].sum()>0]
    assert rho==F(1,len(funded))
    # Canonicalize ties using the archived prior tolerance.
    candidate=scores.copy();candidate[aux]=max(scores)
    ps=np.array([candidate[i]+candidate[j] for i,j in pairs])
    runner=[v for v,x in zip(pairs,ps) if max(ps)-x<=1e-7]
    def avg(items):
        return np.mean([regret(y,p,np.isin(np.arange(k),v)) for v in items])
    raw=float((max(y)-y)@p)
    uniform=avg(pairs)
    assert abs(raw-uniform-uniform_gain(y,p,k,2))<1e-10
    robust=avg(funded)
    assert raw-robust>=float(rho)*raw-1e-10
    return dict(size=k,tied=t,prior=raw,rho=float(rho),all_pairs=uniform,
        supported_pairs=robust,leaders=avg(runner))
def save(out,name,rows):
    pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False,float_format='%.12g',lineterminator='\n')

def data(download):
    by={s:q.reset_index(drop=True) for s,q in B.data().groupby('source')}
    scale=BASE/'results/value/scale'
    old=pd.read_csv(scale/'partial_curves.csv').query('policy=="partial_bound"')
    for s,q in by.items():
        other=by[next(k for k in by if k!=s)]
        z=B.prior(other,B.observed(other),q)
        groups,p,_,_=B.summarize(q,z)
        plans=[(r['cap'],r['products']) for r in json.loads((scale/'partial_orders.json').read_text()) if r['source']==s]
        yield s,q.group_id.values,q.variant_id.to_numpy(),groups,p,z,B.observed(q),plans,old[old.source==s]
    src=BASE/'cache/jm1c02090_si_001.csv';MI.fetch(src,download)
    q,plans,_=check(src)
    z=q.historical.to_numpy();p=q.historical_p.to_numpy();products=q.pair_id.to_numpy()
    groups=[np.array(a) for a in q.groupby('group_id').indices.values()]
    lst=[(r.cap,r.bought.split()) for r in plans.query('fit=="historical" and method=="integrated"').itertuples()]
    seq=pd.read_csv(src,dtype=str).logPeff.to_numpy()
    y=np.array([float(Decimal(seq[int(i[1:])-1])) for i in products])
    ref=pd.read_csv(BASE/'results/closure/macro/scored/scores.csv').query('fit=="historical" and method=="integrated" and radius==0')
    yield 'Rzepiela',q.group_id.values,products,groups,p,z,y,lst,ref

def process(out,download):
    replay=[];items=[];local=[]
    for s,ids,prod,groups,p,z,y,plans,ref in data(download):
        n=len(set(prod))
        for ix in groups:
            assert len(set(prod[ix]))==len(ix)
            if len(ix)>=3: local.append(dict(source=s,group=ids[ix[0]],**pair_replay(y[ix],p[ix],z[ix])))
        for cap,chosen in plans:
            m=len(chosen);assert m==len(set(chosen)) and set(chosen)<=set(prod)
            masks=np.isin(prod,chosen)
            rows=[]
            for ix in groups:
                k=len(ix); seen=masks[ix]; v=y[ix]; q=p[ix]
                loss=float((max(v)-v)@q)
                r=regret(v,q,seen);a=loss if not all(seen) else 0
                assert r<=a+1e-10 and r>=-1.e-10
                ag=uniform_gain(v,q,n,m)
                cf=comb(m,k)/comb(n,k)
                rows.append(dict(source=s,cap=cap,group=ids[ix[0]],k=k,observed=sum(seen),prior=loss,
                    full_only=a,partial=r,extra=max(a-r,0.),random_loss=loss-ag,
                    random_extra=max(0,ag-loss*cf)))
            d=pd.DataFrame(rows)
            observed=ref.loc[ref.cap==cap].iloc[0]
            assert abs(d.partial.mean()-observed.regret)<2.e-10
            target=observed.gain_from_partial if s=='Rzepiela' else observed.regret_full_only-observed.regret
            assert abs(d.extra.mean()-target)<2.e-10
            items.extend(rows)
            for a,h in [('all',d),('binary',d[d.k==2]),('three_plus',d[d.k>=3])]:
                r=h.mean(numeric_only=True)
                replay.append(dict(source=s,cap=cap,spent=m,products=n,stratum=a,
                    groups=len(h),complete=(h.k==h.observed).sum(),possible=((h.observed>=2)&(h.observed<h.k)).sum(),
                    improved=(h.extra>1.e-10).sum(),prior=r.prior,full_only=r.full_only,partial=r.partial,
                    extra=r.extra,random_loss=r.random_loss,random_extra=r.random_extra,
                    share=r.extra/(r.prior-r.partial) if r.prior>r.partial+1.e-10 else None))
    save(out,'panels',replay)
    save(out,'pairs',local)
    p=pd.DataFrame(local)
    results=[dict(source=s,groups=len(z),ties=(z.tied>1).sum(),**z[['prior','rho','all_pairs','supported_pairs','leaders']].mean().to_dict())
            for s,z in p.groupby('source')]
    save(out,'paired_summary',results)
    print(pd.DataFrame(results).to_string(index=False))
    print(pd.DataFrame(replay).query("stratum=='all' and cap in [597,386,173,193,298]").to_string(index=False))

if __name__=='__main__':
    par=argparse.ArgumentParser()
    par.add_argument('--out',type=Path,required=True)
    par.add_argument('--download',action='store_true')
    args=par.parse_args()
    if not __debug__:raise RuntimeError('Verification requires assertions.')
    args.out.mkdir(exist_ok=True,parents=True)
    with rdBase.BlockLogs(),threadpool_limits(1):
        print('LP games and constraints:',check_laws(args.out))
        process(args.out,args.download)
