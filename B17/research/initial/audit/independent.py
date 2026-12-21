"""Independent checks using fixed empirical losses. Run from LaTeX source root."""
import numpy as np
import pandas as pd
from scipy.stats import wasserstein_distance

G = pd.read_csv('Validation/results/group.csv', float_precision='round_trip')
I = pd.read_csv('Validation/results/intervals.csv', float_precision='round_trip')
P = pd.read_csv('Validation/results/policies.csv', float_precision='round_trip')
assert not I.duplicated(['id','A','B','metric']).any()
assert not P.duplicated(['id','policy']).any()

def distribution(rows):
    # Every group contributes the same total mass, including for mixed plans.
    v = rows.pivot(index='group', columns='draw', values='regret')
    w = rows.pivot(index='group', columns='draw', values='w')
    assert (v.index==np.arange(1,len(v)+1)).all()
    assert (v>=0).all().all() and (w>=0).all().all()
    assert (w==w.iloc[0]).all().all() and abs(w.iloc[0].sum()-1)<1e-14
    return v.to_numpy(), w.iloc[0].to_numpy()

def stats(X,wx,Y,wy,idx,s):
    x,y = X[idx],Y[idx]
    D = (x@wx-y@wy).mean(axis=1)
    H = ((x==0)@wx-(y==0)@wy).mean(axis=1)
    C = ((x<=s/2)@wx-(y<=s/2)@wy).mean(axis=1)
    if wx.size==wy.size==1:
        # Integrate the quantile functions directly by sorting equal-mass atoms.
        W = abs(np.sort(x[...,0],axis=1)-np.sort(y[...,0],axis=1)).mean(axis=1)
    else:
        a,b=np.tile(wx,idx.shape[1]),np.tile(wy,idx.shape[1])
        W=np.array([wasserstein_distance(l.ravel(),r.ravel(),a,b) for l,r in zip(x,y)])
    A=(-2*D-W)/s+np.minimum(H,0)
    return np.stack([D,H,C,A])

errors=[]
policy_errors=[]
for fit,g in G.groupby('id'):
    n=g.group.nunique()
    assert g.sigma.nunique()==1
    s=g.sigma.iloc[0]
    assert s>0
    counts=np.random.default_rng(92817).multinomial(n,np.full(n,1/n),size=10000)
    boot=np.repeat(np.arange(n*len(counts)),counts.ravel()).reshape(-1,n)%n
    base=np.arange(n)[None,:]
    loo=np.tile(base,(n,1))[~np.eye(n,dtype=bool)].reshape(n,n-1)
    d={k:distribution(t) for k,t in g.groupby('policy')}
    for tag,t in g.groupby('policy'):
        x,w=d[tag]
        y,wy=d['two']
        D,H,C,A=stats(x,w,y,wy,base,s)[:,0]
        pos_minus_neg=-D/s
        neg=(pos_minus_neg+min(H,0)-A)/2
        hit=((x==0)@w).mean()
        z=dict(groups=n,regret=(x@w).mean(),hit_rate=hit,expected_hits=hit*n,
               coverage=((x<=s/2)@w).mean(),hit_difference=H,pos_area=pos_minus_neg+neg,
               neg_area=neg,advantage=A,Q=(t.miss_second*t.w).sum()/n,reads=(t.reads*t.w).sum())
        test=P[(P.id==fit)&(P.policy==tag)][list(z)].to_numpy()
        assert test.shape==(1,len(z))
        policy_errors.append(np.max(abs(test-np.array(list(z.values())))))
        assert abs(z['reads']-(0 if tag=='initial' else 2*n))<1e-9
    for (a,b),row in I[I.id==fit].groupby(['A','B']):
        def calc(sample):
            return stats(*d[a],*d[b],sample,s)
        theta=calc(base)[:,0]
        lo,hi=np.quantile(calc(boot),[.025,.975],axis=1)
        L=calc(loo)
        vals=np.column_stack([theta,lo,hi,L.min(1),L.max(1)])
        names=['regret_difference','hit_difference','coverage_difference','advantage']
        ref=row.set_index('metric').loc[names,['estimate','low','high','loo_min','loo_max']].to_numpy()
        err=abs(ref-vals).max(axis=1)
        errors.extend(err)
        if fit=='Papp' and a in ['mean','robust']:
            for label,v in zip(names,vals):
                print(f'{fit} {a} - {b} {label} {v[0]:.9f} [{v[1]:.9f}, {v[2]:.9f}] LOO [{v[3]:.9f}, {v[4]:.9f}]')
    print(f'{fit} paired groups {n}, comparison pairs {I[I.id==fit].shape[0]//4}')
assert len(errors)==len(I)==216 and max(errors)<1e-10
assert len(policy_errors)==len(P)==117 and max(policy_errors)<1e-10
print(f'PASS policies {len(policy_errors)}, max absolute discrepancy {max(policy_errors):.6g}')
print(f'PASS intervals {len(errors)}, max absolute discrepancy {max(errors):.6g}')

# Forest-vs-integer allocation, comparing saved per-group outcomes.
F=pd.read_csv('data/f3/groups.csv')
S=pd.read_csv('data/f3/summary.csv').set_index('task')
assert len(S)==F.task.nunique()==6
moved=0
for t,rows in F.groupby('task'):
    x=rows.for_reads-rows.int_reads
    dy=rows.for_loss-rows.int_loss
    dz=rows.for_bound-rows.int_bound
    assert x.sum()==0 and rows.for_reads.sum()==2*len(rows)
    new=(x>0)&(rows.int_reads==0)
    q=dict(groups=len(x),dropped=(x<0).sum(),expanded=((x>0)&~new).sum(),newly_opened=new.sum(),
           moved=x[x>0].sum(),to_new=x[new].sum(),observed_gap=dy.mean(),risk_gap=dz.mean())
    assert np.allclose(S.loc[t,list(q)].astype(float),list(q.values()),atol=1e-9,rtol=1e-8)
    moved+=q['moved']
    print(f'{t}   groups {len(x)}   shifted {q["moved"]}   observed gap {dy.mean():.10g}   adverse gap {dz.mean():.10g}')
assert moved==2680
print(f'PASS allocation shifts {moved}')
# Interpret summary rows only; raw reference acquisition was not rerun here.
teams=pd.read_csv('data/fs1/teams.csv')
for _,r in teams.iterrows():
    print(f'{r.pool}   agreement {r.agreement:.9f}, NH {r.NH:.9f}, relative reductions (%) vs D-opt greedy/exchange/nested '+
          ' / '.join(f'{100*(1-r.agreement/r[b]):.6f}' for b in ['greedy','exchange','nested']))
prices=pd.read_csv('data/fs1/prices.csv')
for _,r in prices[prices.price==1].iterrows():
    print(f'unit price {r.policy}   regret {r.regret:.10g}   references {r.refs:g}   direct {r.direct:.10g}   spend {r.spend:.10g}')
