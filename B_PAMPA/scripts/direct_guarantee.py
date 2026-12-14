"""Menu-wise robust improvement after a subset of direct reads. See SAFE_PROTOCOL.md."""
import argparse,itertools as it,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtr
from threadpoolctl import threadpool_limits
import budget_joint as b

def protected(p,read,e):
    """Unmeasured entries are NaN. e can be a vector. No imputation."""
    e=np.broadcast_to(np.asarray(e,dtype=float),p.shape)
    assert np.all(e>=0) and np.all(np.isfinite(e)) and np.all(p>=0) and abs(sum(p)-1.)<1e-10
    q=p.copy()
    ok=np.isfinite(read)
    if ok.sum()<2:return q,0.
    lower=np.where(ok,read-e,-np.inf)
    upper=np.where(ok,read+e,np.inf)
    j=np.argmax(lower)
    transfer=upper<lower[j]
    gain=(lower[j]-upper[transfer])@p[transfer]
    q[transfer]=0.
    q[j]+=p[transfer].sum()
    assert abs(sum(q)-1)<1e-12
    return q,gain

def plan_menu(m,cov,mu,sigma,e):
    delta=mu[m][None,:]-mu[m][:,None]-2*e
    var=cov.diagonal()[m]
    sd=sigma*np.sqrt(np.maximum(0.,var[:,None]+var[None,:]-2*cov[np.ix_(m,m)]))
    z=np.divide(delta,sd,out=np.zeros_like(delta),where=sd>0)
    h=np.where(sd>0,sd*np.exp(-z*z/2)/np.sqrt(2*np.pi)+delta*ndtr(z),0)
    return np.maximum(0.,h)

def design(parts,C,mu,sigma,e):
    models=('safe','exposure','complete')
    options={n:[] for n in models}
    mapping=[]
    for c in parts:
        local={n:[] for n in models}
        joins=[]
        start=0
        for j,w in zip(c.local,c.weights):
            m=c.idx[start:start+len(j)]
            ids=c.ids[j]
            start+=len(j)
            p=b.probs(mu[m])
            joins.append((ids,w,p,plan_menu(m,C,mu,sigma,e)))
            mapping.append((m,ids,w,p))
        for count in range(len(c.ids)+1):
            if count==1:continue
            for S in it.combinations(c.ids,count):
                scores=dict.fromkeys(models,0.)
                for ids,w,p,A in joins:
                    mask=np.isin(ids,S)
                    if mask.sum()<2:continue
                    scores['complete']+=w*mask.all()
                    scores['exposure']+=w*p[mask].sum()
                    scores['safe']+=w*p[mask]@A[np.ix_(mask,mask)].max(axis=1)
                for name in models:
                    local[name].append((count,tuple(S),scores[name],0.,None))
        for n in models:options[n].append(local[n])
    return {n:{0:b.knapsack(x)} for n,x in options.items()},mapping

def experiment(f,y,K,sigma,q,mu,prior):
    menus=b_menus(q)
    products=list(zip(f.source,f.variant_smiles))
    weights=[]
    for m in menus:
        t=f.loc[m[0]]
        a=q[q.cluster==t.cluster]; d=a[a.source==t.source]; c=d[d.backbone==t.backbone]
        weights.append(1/(q.cluster.nunique()*a.source.nunique()*d.backbone.nunique()*c.group_id.nunique()))
    parts=b.components(menus,weights,products)
    C=K+.125*np.eye(len(K))
    for e in [0.,.01,.05]:
        tables,mp=design(parts,C,mu,sigma,e)
        cache={}
        for (name,table),price,B in it.product(tables.items(),b.PRICES,b.BUDGETS):
            utility,(cost,k,ids),_=b.choose(table,B,price)
            if ids not in cache:
                visible=np.full(len(f),np.nan)
                visible[list(ids)]=y[list(ids)]
                r=h=initial=cert=changed=0.
                for m,indices,w,p in mp:
                    values=visible[indices]
                    out,gain=protected(p,values,e)
                    truth=y[m]
                    np.testing.assert_allclose(y[indices],truth,atol=1e-13,rtol=0)
                    assert (out-p)@truth+1e-12>=gain>=0 and (out[~np.isfinite(values)]==p[~np.isfinite(values)]).all()
                    r+=w*(truth.max()-truth)@out
                    initial+=w*(truth.max()-truth)@p
                    h+=w*(truth>=truth.max()-b.TOL)@out
                    cert+=w*gain
                    changed+=int(np.max(abs(out-p))>1e-12)
                assert initial-r+1e-12>=cert
                if e==0:assert abs(initial-r-cert)<1e-10
                cache[ids]=dict(regret=r,hit=h,baseline=initial,guaranteed=cert,changed=changed)
            yield dict(team=q.cluster.iloc[0],prior=prior,radius=e,price=str(price or 'off'),budget=B,policy=name,
                **cache[ids],read_count=len(ids),spend=cost,criterion=utility,bought=' '.join(f.pair_id[list(ids)]))

def b_menus(q):
    return [g.index.to_numpy() for _,g in q.groupby('group_id',sort=False)]

def main(args):
    import frontier_external as F
    f,y=F.outside()
    mu=pd.read_csv(args.prior).set_index('pair_id').loc[f.pair_id,'prior'].to_numpy()
    K=F.L.matrices(f)[0]
    sigma,n=b.calibration(F.L)
    rows=[]
    for arm,cut,ref,q,paths in F.instances(f):
        if arm not in ('external','recovered'):continue
        for name,val in [('NH',mu),('flat',np.zeros(len(f)))]:
            for row in experiment(f,y,K,sigma,q,val,name):rows.append(dict(arm=arm,**row))
    df=pd.DataFrame(rows)
    assert len(df)==9*2*3*6*8*3
    keys=['arm','prior','radius','price','policy']
    metrics=['regret','hit','baseline','guaranteed','changed','read_count','spend']
    out=args.out;out.mkdir(exist_ok=True,parents=True)
    for filename,extra in [('summary',[]),('teams',['team']),('budgets',['budget'])]:
        t=df.groupby(keys+extra,as_index=False)[metrics].mean()
        t.to_csv(out/(filename+'.csv'),index=False,float_format='%.12g')
        if filename=='summary': print(t.query('arm=="external" and price=="1"').to_string(index=False))
    df.to_csv(out/'cells.csv',index=False,float_format='%.12g')
    print('Checked',len(df),'budgeted outcomes with sigma',sigma)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--prior',type=Path,default=b.ROOT/'results/value/prior/predictions.csv')
    p.add_argument('--out',type=Path,required=True)
    with threadpool_limits(1):main(p.parse_args())
