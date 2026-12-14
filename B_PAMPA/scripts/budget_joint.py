"""One budget for pooled paired references and local direct measurements.
See results/value/BUDGET_PROTOCOL.md. Planning functions accept no observed outcomes.
"""
import itertools as it
import argparse, json
from pathlib import Path
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.special import ndtr
from threadpoolctl import threadpool_limits

ROOT=Path(__file__).resolve().parents[1]
TOL=1e-7
PRICES=(1,2,3,4,8,None)
BUDGETS=range(2,17,2)
@dataclass
class Component:
    ids: np.ndarray                 # first slot per product
    idx: np.ndarray                 # all slots in component
    local: list                     # menu -> local products
    weights: np.ndarray
    T: np.ndarray                   # slot scores -> coherent product scores
    a: np.ndarray                   # pair contrasts
    w: np.ndarray                   # pair weights

def components(menus,weights,products):
    groups=[]
    for j,m in enumerate(menus):
        p={products[i] for i in m}
        assert len(p)==len(m)>=2
        overlap=[g for g in groups if p&g[0]]
        idx=[j]
        for g in overlap:
            p.update(g[0]); idx.extend(g[1]); groups.remove(g)
        groups.append((p,sorted(idx)))
    res=[]
    for _,js in sorted(groups,key=lambda g:g[1]):
        idx=np.concatenate([menus[j] for j in js])
        pos={}
        for i in idx: pos.setdefault(products[i],i)
        ids=np.array(list(pos.values()))
        lookup={p:j for j,p in enumerate(pos)}
        inv=np.array([lookup[products[i]] for i in idx])
        n=len(pos); A=np.eye(n)[inv]; H=np.eye(len(idx)); k=0
        local=[]; a=[]; w=[]
        for j in js:
            size=len(menus[j])
            z=inv[k:k+size]
            local.append(z)
            for i,h in it.combinations(z,2):
                a.append(np.eye(n)[i]-np.eye(n)[h]); w.append(weights[j]/(size-1))
            H[k:k+size,k:k+size]-=1/size
            k+=size
        T=np.linalg.pinv(H@A)
        np.testing.assert_allclose(T@A,np.eye(n)-1/n,atol=1e-11)
        res.append(Component(ids,idx,local,np.asarray(weights)[js],T,np.array(a),np.array(w)))
    return res

def benefit(gap,variance):
    """Normal positive-part expectation minus baseline positive part."""
    t=np.sqrt(np.maximum(0.,variance))
    z=np.divide(np.abs(gap),t,out=np.zeros_like(t),where=t>0)
    return np.maximum(0.,t*(np.exp(-z*z/2)/np.sqrt(2*np.pi)-z*ndtr(-z)))

def condition(C,mu,order,c):
    l,r=order.T
    M=C[:,l]-C[:,r]
    V=c.T@M[c.idx]
    U=c.T@C[np.ix_(c.idx,c.idx)]@c.T.T
    L=np.linalg.solve(M[l]-M[r],V.T).T
    return c.T@mu[c.idx], L, U,U-L@V.T

def local_options(C,mu,sigma,order,c):
    mean,L,U,R=condition(C,mu,order,c)
    diff=c.a@mean
    eye=np.eye(len(c.ids))
    for n in range(len(c.ids)+1):
        if n==1:continue
        for ids in it.combinations(range(len(c.ids)),n):
            if ids:
                E=eye[list(ids[1:])]-eye[ids[0]]
                D=np.linalg.solve(E@R@E.T,E@R).T
                post=R-D@E@R
            else:
                E=np.empty((0,len(eye)));D=E.T;post=R
            gain=c.w@benefit(diff,sigma**2*np.sum((c.a@(U-post))*c.a,axis=1))
            coverage=sum(w for w,p in zip(c.weights,c.local) if set(p)<=set(ids))
            yield n,tuple(int(c.ids[i]) for i in ids),gain,coverage,(mean,L,D,E)

def better(x,y):
    if y is None:return True
    v=x[0]-y[0]
    return v>1e-12 or (abs(v)<=1e-12 and x[1]<y[1])

def knapsack(options,coverage=False,cap=16):
    """State b keeps exact product count. No gain roundoff beyond 1e-12 tie convention."""
    state={0:(0.,(),())}
    for opts in options:
        new={}
        for used,(val,idx,readout) in state.items():
            for n,ids,gain,cov,mats in opts:
                if n+used>cap:continue
                row=(val+(cov if coverage else gain),tuple(sorted(idx+ids)),readout+((ids,mats),))
                if better(row,new.get(n+used)):new[n+used]=row
        state=new
    return state

def frontier(C,mu,sigma,order,parts,cap=16):
    assert np.isfinite(mu).all() and sigma>0
    out={}
    for k in range(len(order)+1):
        opt=[list(local_options(C,mu,sigma,order[:k],c)) for c in parts]
        if k==0:cov=knapsack(opt,True,cap)
        out[k]=knapsack(opt,False,cap-2*k)
    return out,cov

def choose(table,budget,price,ks=None):
    best=None
    for k in (table if ks is None else ks):
        for n,row in table[k].items():
            if price is None and n:continue
            spend=2*k+n*(price or 0)
            if spend>budget:continue
            cand=(row[0],(spend,k,row[1]),row[2])
            if better(cand,best):best=cand
    assert best is not None
    return best

def predict(plan,parts,order,mu,visible,rule='joint'):
    _,(_,k,ids),readout=plan
    l,r=order[:k].T
    z=visible[l]-visible[r]-mu[l]+mu[r]
    scores=np.full(len(mu),np.nan)
    assert np.isfinite(z).all()
    for c,(bought,(m,L,D,E)) in zip(parts,readout,strict=True):
        pred=m+L@z
        if bought:
            direct=visible[list(bought)]
            assert np.isfinite(direct).all()
            pred+=D@(direct[1:]-direct[0]-E@pred)
        for menu in c.local:
            ii=c.ids[menu]
            if rule=='coverage' and not set(ii)<=set(bought):continue
            scores[ii]=pred[menu]
    return scores

def probs(x):
    ok=x>=x.max()-TOL
    return ok/ok.sum()

def raw_scores(C,order,mu,y):
    l,r=order.T
    V=C[:,l]-C[:,r]
    x=np.linalg.solve(V[l]-V[r],y[l]-y[r]-mu[l]+mu[r])
    return mu+V@x

def evaluate(design,parts,order,mu,y,truth,C,rule,menus,products,w):
    value,(cost,k,ids),readout=design
    visible=np.full(len(mu),np.nan)
    visible[order[:k].ravel()]=y[order[:k].ravel()]
    visible[list(ids)]=y[list(ids)]
    if rule=='reference':scores=raw_scores(C,order[:k],mu,visible)
    elif rule=='free' or (rule=='all_or_free' and not ids):scores=mu
    else:scores=predict(design,parts,order,mu,visible,rule)
    pos={products[i]:i for c in parts for i in c.ids}
    loss=hit=0.
    for m,weight in zip(menus,w,strict=True):
        ii=np.array([pos[products[i]] for i in m])
        if rule=='coverage' and not set(ii)<=set(ids):score=mu[m]
        elif rule in ('free','reference') or (rule=='all_or_free' and not ids):score=scores[m]
        else:score=scores[ii]
        assert np.isfinite(score).all()
        pr=probs(score)
        yt=truth[m]
        loss+=weight*(yt.max()-yt)@pr
        hit+=weight*(yt>=yt.max()-TOL)@pr
    return loss,hit

def study(K,mu,sigma,order,menus,products,w,y,truth,prices,labels,seconds=None):
    C=K+.125*np.eye(len(K))
    assert abs(sum(w)-1)<1e-11 and set(np.concatenate(menus)).isdisjoint(order.ravel())
    parts=components(menus,w,products)
    unique=sum(len(c.ids) for c in parts)
    for c in parts:
        pos={products[i]:i for i in c.ids}
        for i in c.idx:
            assert abs(y[pos[products[i]]]-y[i])<1e-10 and abs(truth[pos[products[i]]]-truth[i])<1e-10
    table,cov=frontier(C,mu,sigma,order,parts)
    for price,B in it.product(prices,BUDGETS):
        all_ok=price is not None and unique*price<=B
        ref=choose({B//2:{0:table[B//2][0]}},B,price)
        free=choose(table,0,price,[0])
        plans={'free':free,'reference':ref,
            'all_or_free':choose({0:{unique:table[0][unique]}},B,price) if all_ok else free,
            'coverage':choose({0:cov},B,price),
            'direct':choose(table,B,price,[0]),
            'joint':choose(table,B,price)}
        assert plans['joint'][0]+1e-10>=max(ref[0],plans['direct'][0])
        for rule,design in plans.items():
            gain,(cost,k,ids),_=design
            loss,hit=evaluate(design,parts,order,mu,y,truth,C,rule,menus,products,w)
            if all_ok and rule in ('coverage','direct','all_or_free','joint') and truth is y:
                assert loss<1e-7, (labels,rule,loss,B,price)
            hrs=0. if seconds is None else (seconds[order[:k]].sum()+seconds[list(ids)].sum())/3600
            yield dict(price=str(price or 'off'),budget=B,policy=rule,regret=loss,hit=hit,spend=cost,
                       reference_pairs=k,direct_reads=len(ids),mixed=int(k>0 and len(ids)>0),
                       full_feasible=int(all_ok),full_size=unique,criterion=gain,run_hours=hrs,
                       reference_order=' '.join(str(labels[i]) for i in order[:k].ravel()),
                       bought=' '.join(str(labels[i]) for i in ids))

def calibration(L):
    d=L.bank_data().reset_index(drop=True)
    y=pd.read_csv(L.m.EDITS,usecols=['pair_id','variant_y']).set_index('pair_id').loc[d.pair_id,'variant_y'].to_numpy()
    i,j=np.stack([a for a in L.menus(d) if len(a)==2]).T
    K=L.base.design_matrix(d)
    var=K[i,i]+K[j,j]-2*K[i,j]+.25
    sigma=float(np.sqrt(np.mean((y[i]-y[j])**2/var)))
    return sigma,len(i)

def pampa(prior):
    import frontier_external as F
    f,y=F.outside()
    K=F.L.matrices(f)[0]
    lookup=dict(zip(f.pair_id,f.index))
    mu=pd.read_csv(prior).set_index('pair_id').loc[f.pair_id,'prior'].to_numpy()
    products=list(zip(f.source,f.variant_smiles))
    sigma,n=calibration(F.L)
    rows=[]
    for arm,cut,ref,q,paths in F.instances(f):
        assert set(q.cluster).isdisjoint(ref.cluster)
        order=np.column_stack([paths[paths.policy=='leading'][key].map(lookup).to_numpy() for key in ('left','right')])
        assert order.shape==(8,2) and set(order.ravel())<=set(ref.index)
        menus=F.L.menus(q)
        w=[]
        for m in menus:
            t=f.loc[m[0]]
            a=q[q.cluster==t.cluster]; b=a[a.source==t.source]; c=b[b.backbone==t.backbone]
            w.append(1/(q.cluster.nunique()*a.source.nunique()*b.backbone.nunique()*c.group_id.nunique()))
        for name,prior in [('flat',np.zeros(len(f))),('NH',mu)]:
            if name=='NH' and arm in ('calendar','events'):continue
            for row in study(K,prior,sigma,order,menus,products,w,y,y,PRICES,list(f.pair_id)):
                rows.append(dict(arm=arm,cut=cut,team='+'.join(sorted(q.cluster.unique())),prior=name,**row))
    return pd.DataFrame(rows),dict(sigma=sigma,binary_calibration_menus=n)

def amlb(cache):
    from amlb_transfer import load_amlb
    rows=[]
    for rev in (False,True):
        a=load_amlb(cache,download=False,reverse=rev)
        order=a['pairs'][a['order']]
        menus=list(a['pairs'][~a['reference_mask']])
        N=len(a['K'])
        for row in study(a['K'],np.zeros(N),1.,order,menus,list(range(N)),[1/len(menus)]*len(menus),
                         a['y'],a['y_eval'],[1],list(range(N)),a['seconds']):
            row['regret']*=100.
            rows.append(dict(arm='AMLB',cut='reverse' if rev else 'primary',team='all',prior='flat',**row))
    return pd.DataFrame(rows)

METRICS=['regret','hit','spend','reference_pairs','direct_reads','mixed','full_feasible','run_hours']
def run(args):
    out=args.out
    out.mkdir(exist_ok=True,parents=True)
    data,meta=pampa(args.prior)
    if args.amlb is not None:data=pd.concat([data,amlb(args.amlb)],ignore_index=True)
    keys=['arm','cut','prior','price','policy']
    df=data.groupby(keys,as_index=False)[METRICS].mean()
    e=df[(df.arm=='external')&(df.price=='1')].set_index(['prior','policy'])
    for i,j,expected in [('NH','free',.039355),('flat','reference',.080625),('flat','free',.122978)]:
        assert abs(e.loc[(i,j),'regret']-expected)<1e-6
    assert not data.duplicated(keys+['team','budget']).any()
    assert not data.regret.isna().any()
    for key,t in [('cells',data),('summary',df),('per_team',data.groupby(keys+['team'],as_index=False)[METRICS].mean()),
                  ('budgets',data.groupby(keys+['budget'],as_index=False)[METRICS].mean())]:
        t.to_csv(out/(key+'.csv'),index=False,float_format='%.12g')
    (out/'checks.json').write_text(json.dumps(dict(**meta,rows=len(data)),indent=2)+'\n')
    print(meta, len(data));print(e.to_string())
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--prior',type=Path,default=ROOT/'results/value/prior/predictions.csv')
    p.add_argument('--amlb',type=Path)
    with threadpool_limits(1):run(p.parse_args())
