"""B127. Rebuild from both sides following primary-source adjudication.

Keeps the original B125/B126 record untouched. No response enters a design.
Run after the original lock. See EXTERNAL_VALIDATION.md for the audit trail.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from itertools import product,combinations
from threadpoolctl import threadpool_limits
from rdkit import rdBase
import multicentre_lock as L
import multicentre_score as S
import multicentre_influence as I
from exact_prefix import solve,objective
from multicentre_lock import pa,DIR,base,m,bench

EXCLUDE={'2018_Kaneda'}
def oracle(k,s,h,q,pairs,a,bb,policies):
    left,right=pairs.T
    i,j,w=pa._contrasts(q,len(k))
    u=k[:,left]-k[:,right]
    v=s[:,left]-s[:,right]
    r=u[left]-u[right]+.25*np.eye(len(pairs))
    cross=((u[i]-u[j]).T*w)@(v[i]-v[j])
    eig,vec=np.linalg.eigh((cross+cross.T)/2)
    p=(vec*np.maximum(eig,0))@vec.T
    b=np.sum((h[left]-h[right])**2,axis=1)/np.diag(r)
    exact,num,fixed=solve(r,bb,8,positive=p,bonus=b,alpha=a)
    def idx(o):
        return np.array([np.flatnonzero(left==item)[0] for item in o[:,0]])
    def score(o,j):
        return objective(r,p,b,a,o)[j]
    gaps={}
    for z,order in policies.items():
        if z not in ('greedy','exchange','leading'):continue
        j=int(z=='leading')
        opt,val=exact[j]
        assert abs(score(opt,j)-val)<1e-10
        gaps[z]=val-score(idx(order),j)
        assert gaps[z]>-1e-10
    d=idx(policies['exchange'])
    fixed_gaps=[v-np.linalg.slogdet(r[np.ix_(d[:i],d[:i])])[1] for i,(o,v) in enumerate(fixed,1)]
    return ({'D_nested':pairs[exact[0][0]],'leading_exact':pairs[exact[1][0]]},
             [pairs[o] for o,v in fixed],dict(subsets=num,**gaps,
             fixed_larger=sum(v>1e-10 for v in fixed_gaps),fixed_max=max(fixed_gaps)))

def random_order(rng,pairs,bb,n):
    ix=rng.permutation(len(pairs))
    return pairs[ix[np.sort(np.unique(bb[ix],return_index=True)[1])[:n]]]

def predict(gram,ind,sets,y):
    # One matrix solve per set, vectorised over schedules.
    o=np.asarray(sets)
    i,j=o[:,:,0],o[:,:,1]
    assert not np.intersect1d(o,ind).size and np.array_equal(i+1,j)
    a=i[:,:,None]
    b=i[:,None,:]
    r=gram[a,b]-gram[a,b+1]-gram[a+1,b]+gram[a+1,b+1]+np.eye(i.shape[1])*.25
    w=np.linalg.solve(r,(y[i]-y[j])[:,:,None])[:,:,0]
    cross=gram[ind[:,None,None],i]-gram[ind[:,None,None],j]
    z=(cross*w[None,:,:]).sum(axis=2)
    assert np.isfinite(z).all()
    return z

def evaluate(x,y,out):
    out.mkdir(parents=True,exist_ok=True)
    records=[]; designs=[]; exact=[]; ledger=[]
    rng=np.random.default_rng(S.SEED)
    k,s,h=L.matrices(x)
    def run(label,f,gram,t,q,plans,pairs,bb,a,add=False,random=True):
        n=len(plans['leading'])
        held=q.cluster.iloc[0] if q.cluster.nunique()==1 else 'all'
        ind=q.index.to_numpy()
        assert not np.intersect1d(ind,pairs).size
        assert len(set(bb))>=n
        ledger.append(dict(arm=label,held=held,pairs=n,pool=len(pairs),backbones=len(set(bb)),
                           menus=q.group_id.nunique(),coefficient=a))
        if add:
            other,fixed,diagnosis=oracle(k,s,h,L.menus(q),pairs,a,bb,plans)
            exact.append(dict(held=held,**diagnosis))
            plans={**plans,**other}
        if random:draws=[random_order(rng,pairs,bb,n) for _ in range(S.N)]
        for pol,order in plans.items():
            assert not np.intersect1d(ind,order).size
            assert f.loc[order[:,0],'flat' if label=='flat7' else 'backbone'].nunique()==n
            for stage,(i,j) in enumerate(order,1):
                designs.append(dict(arm=label,held=held,policy=pol,cost=stage*2,source=f.source[i],
                                    left=f.pair_id[i],right=f.pair_id[j]))
        for cost in range(1,n+1):
            controls={name:order[:cost] for name,order in plans.items()}
            if add:
                controls['D_fixed']=fixed[cost-1]
                for i,j in fixed[cost-1]:
                    designs.append(dict(arm=label,held=held,policy='D_fixed',cost=cost*2,source=f.source[i],
                                        left=f.pair_id[i],right=f.pair_id[j]))
            obs=list(controls.values())+([r[:cost] for r in draws] if random else [])
            z=predict(gram,ind,obs,t)
            for j,order in enumerate(controls.values()):
                diff=t[order[:,0]]-t[order[:,1]]
                direct=base.adjust(gram,np.zeros((len(gram),1)),ind,order[:,0],order[:,1],diff)[:,0]
                np.testing.assert_allclose(direct,z[:,j],atol=1e-10,rtol=0)
            for ix in L.menus(q.reset_index(drop=True)):
                g=q.iloc[ix]
                row=g.iloc[0]
                gap=t[g.index].max()-t[g.index]
                best=abs(z[ix]-z[ix].max(axis=0))<=1e-7
                prob=best/best.sum(axis=0)
                opts={key:prob[:,j] for j,key in enumerate(controls)}
                if random:opts['random']=prob[:,len(controls):].mean(axis=1)
                opts['uniform']=np.ones(len(ix))/len(ix)
                for key,pi in opts.items():
                    records.append(dict(**{col:row[col] for col in S.U},observed_parent=bool(row.parent),
                         arm=label,policy=key,cost=cost*2,regret=pi@gap,hit=pi@(gap<=1e-7)))
    for held,q in x.groupby('cluster'):
        ref=x[x.cluster!=held]
        assert not any(L.separation(ref,q).values())
        plans,a,pairs=L.choices(k,s,h,ref,L.menus(q),x,plus=True)
        run('external',x,k,y,q,plans,pairs,x.backbone.values[pairs[:,0]],a,add=True)
        for label,field in [('chiral7','backbone'),('flat7','flat')]:
            alt=I.policies(k,s,h,ref.assign(backbone=ref[field]),q,7)
            run(label,x,k,y,q,alt,pairs,x[field].values[pairs[:,0]],a,random=False)
    donors=pd.read_csv(m.EDITS,usecols=['pair_id','variant_y','source'])
    donors=donors[donors.source.isin(base.SOURCES)].set_index('pair_id')
    for name,bank in L.bank_data().groupby('source'):
        ref=bank.reset_index(drop=True)
        f=pd.concat([ref,x],ignore_index=True)
        q=f.iloc[len(ref):]
        assert not any(L.separation(ref,q).values())
        truth=np.r_[donors.loc[ref.pair_id,'variant_y'].values,y]
        gram,state,nh=L.matrices(f)
        z=len(ref)
        alpha=pa.PanelAllocator(gram,state,nh,L.menus(ref)).coefficient
        allow=L.validate_donor(ref,name,gram[:z,:z],state[:z,:z],nh[:z],alpha)
        plans,a,pairs=L.choices(gram,state,nh,ref,L.menus(q),f,allow)
        run(name,f,gram,truth,q,plans,pairs,f.backbone.values[pairs[:,0]],a)
    df=pd.DataFrame(records)
    assert not df.duplicated(S.C+S.U+['cost']).any()
    assert df.groupby(S.C).group_id.nunique().eq(x.group_id.nunique()).all()
    g,pop=S.audit(df)
    by=S.reduce(df,c=S.C+['cost']).groupby(S.C+['cost'],as_index=False)[S.METRIC].mean()
    for name,tab in [('panels',df),('clusters',g),('estimates',pop),('budgets',by),
                     ('instances',ledger),('orders',designs),('optimality',exact)]:
        pd.DataFrame(tab).to_csv(out/(name+'.csv'),index=False,lineterminator='\n',float_format='%.12g')
    print(pop.loc[pop.population=='primary'].to_string(index=False),flush=True)
    return g

def diagnostic(x,y,g,out):
    # Recompute all clusters after removing whole research teams.
    k,s,h=L.matrices(x)
    labels=sorted(x.cluster.unique())
    z=np.array(list(product([1,-1],repeat=len(labels))))
    centre=pd.Series(y).groupby(x.cluster).transform('mean').values[:,None]
    flip=(y[:,None]-centre)*z[:,np.searchsorted(labels,x.cluster)].T+centre
    exact={}
    for held,q in x.groupby('cluster'):
        d=I.policies(k,s,h,x[x.cluster!=held],q,8)
        for key,o in d.items():
            v=I.losses(x,q,k,o,flip)
            ref=g[(g.policy==key)&(g.cluster==held)&(g.arm=='external')].regret.item()
            assert abs(v[0]-ref)<1e-11
            exact[key]=exact.get(key,0)+v/len(labels)
    signs=pd.DataFrame(exact)
    signs.insert(0,'signs',[''.join('+' if val>0 else '-' for val in row) for row in z])
    signs.to_csv(out/'reflections.csv',index=False,float_format='%.12g')
    rows=[]
    for dropped in [(),*combinations(labels,1),*combinations(labels,2)]:
        view=x[~x.cluster.isin(dropped)]
        splits=[(view[view.cluster!=key],q) for key,q in view.groupby('cluster')]
        bound=min(f[f.groupby('group_id').pair_id.transform('size')==2].backbone.nunique() for f,q in splits)
        for n in [8,7,6,4]:
            if bound<n:continue
            vals={p:[] for p in ['greedy','exchange','leading']}
            for f,q in splits:
                for key,order in I.policies(k,s,h,f,q,n).items():
                    vals[key].append(I.losses(x,q,k,order,y[:,None]).item())
            rows.append(dict(pairs=n,removed=len(dropped),drop='|'.join(dropped) or 'none',
                             min_available=bound,**{key:np.mean(v) for key,v in vals.items()}))
    df=pd.DataFrame(rows)
    df.to_csv(out/'refits.csv',index=False,float_format='%.12g')
    print('Refit wins')
    print(df.assign(win=df.leading<df[['greedy','exchange']].min(axis=1)).groupby(['pairs','removed']).win.agg(['size','sum']))
    for pol in ['greedy','exchange']:
        d=signs.leading-signs[pol]
        print(pol,'reflections',sum(d<=d[0]+1e-10),len(d))

def main(out):
    x=S.check()
    x=x[~x.source.isin(EXCLUDE)].reset_index(drop=True)
    L.checked_options(x)
    y=S.observed(x)
    print('Reviewed',x.cluster.nunique(),x.source.nunique(),x.backbone.nunique(),
          x.flat.nunique(),x.group_id.nunique(),len(x),x.variant_smiles.nunique(),flush=True)
    g=evaluate(x,y,out)
    diagnostic(x,y,g,out)
    bench.save(out/'manifest.json',{p.name:bench.digest(p) for p in
        [*sorted(out.glob('*.csv')),Path(__file__),Path(I.__file__),Path(S.__file__),DIR/'lock/lock.json']})

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    with threadpool_limits(limits=1),rdBase.BlockLogs():main(p.parse_args().out)
