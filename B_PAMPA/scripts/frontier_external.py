"""B132. Reuse the historical orders exactly. No numerical fitting on an outside example."""
import argparse
from pathlib import Path
import json
import numpy as np
import pandas as pd
from rdkit import rdBase
from threadpoolctl import threadpool_limits
from recovered_query import recover,primary,L,S,DIR
from normalized_decision import views,probabilities,summarize
from publication_replay import events

ROOT=DIR.parent/'frontier'
POLICIES=('leading','greedy','exchange')

def outside():
    x=S.check()
    x=x[~x.source.isin(primary.EXCLUDE)].reset_index(drop=True)
    t,y,_=recover()
    return pd.concat([x,t],ignore_index=True),np.r_[S.observed(x),y]


def instances(f):
    x=f[f.source!='2021_Golosov']
    o=pd.read_csv(DIR/'reviewed/orders.csv').query('arm=="external"')
    for team,q in x.groupby('cluster'):
        yield 'external','all',x[x.cluster!=team],q,o[o.held==team]
    o=pd.read_csv(DIR/'recovered/sets.csv').query('cost==16')
    yield 'recovered','all',x,f[f.source=='2021_Golosov'],o
    yr=f.source.str[:4].astype(int)
    first=yr.groupby(f.cluster).transform('min')
    o=pd.read_csv(DIR/'calendar/orders.csv').query('cost==16')
    for year,t in o.groupby('end'):
        yield 'calendar',str(year),f[yr<=year],f[first>year],t
    o=pd.read_csv(ROOT/'events/orders.csv')
    for info,ref,q in events(f):
        if info['eligible']:
            yield 'events','all',ref,q,o[o.target==info['target']]


def aggregate(df,unit):
    c=['experiment','cutoff','policy','view','rule']+unit
    g=S.reduce(df,c=c)
    m=g.groupby(c,as_index=False)[S.METRIC].mean()
    return g,m


def run(f,y,out):
    out.mkdir(exist_ok=True,parents=True)
    keep=pd.read_csv(ROOT/'development/criterion.csv',index_col=0).minimax.idxmin()
    assert keep=='shell'
    lookup=dict(zip(f.pair_id,f.index))
    rows=[]
    records=[]
    kernels=dict(views(*L.matrices(f)))
    for arm,cutoff,ref,q,paths in instances(f):
        assert set(q.cluster).isdisjoint(ref.cluster) and not any(L.separation(ref,q).values())
        menus=L.menus(q)
        for pol in POLICIES:
            path=paths[paths.policy==pol]
            order=np.column_stack([path[key].map(lookup).to_numpy() for key in ('left','right')])
            assert order.shape==(8,2) and set(order.ravel())<=set(ref.index)
            assert f.backbone[order[:,0]].nunique()==8
            assert np.array_equal(f.group_id.values[order[:,0]],f.group_id.values[order[:,1]])
            dy=y[order[:,0]]-y[order[:,1]]
            for view,k in kernels.items():
                idx,start,probs,info=probabilities(k,order,dy,menus)
                for rule,(loss,hit) in summarize(y[idx],start,probs).items():
                    if rule=='uniform' and (pol!='leading' or view!='fingerprint'):
                        continue
                    for i,menu in enumerate(menus):
                        item=f.loc[menu[0]]
                        base=(arm,cutoff,pol,view,rule,item.cluster,item.source,item.backbone,item.group_id)
                        for j in range(8):
                            rows.append((*base,2*(j+1),loss[i,j],hit[i,j]))
                if view in ['fingerprint',keep]:
                    for i,menu in enumerate(menus):
                        for u,loc in enumerate(menu):
                            for j in range(8):
                                records.append((arm,cutoff,pol,view,f.cluster[loc],f.group_id[loc],
                                   f.pair_id[loc],2*(j+1),probs['minimax'][start[i]+u,j]))
    df=pd.DataFrame(rows,columns=['experiment','cutoff','policy','view','rule',*S.U,'cost','regret','hit'])
    pr=pd.DataFrame(records,columns=['experiment','cutoff','policy','view','team','group_id','option','cost','probability'])
    g,m=aggregate(df,[])
    _,b=aggregate(df,['cost'])
    primary_rows=m[((m.view==keep)&(m.rule=='minimax'))|((m.view=='fingerprint')&m.rule.isin(['hard','uniform']))]
    for name,tab in [('primary',primary_rows),('estimates',m),('teams',g),('budgets',b),
                     ('probabilities',pr),('primary_menus',df[((df.view==keep)&(df.rule=='minimax'))])]:
        tab.to_csv(out/(name+'.csv'),index=False,float_format='%.13g')
    # Check every historical hard and uniform summary against its own original population.
    n=0
    for t in primary_rows[primary_rows.view=='fingerprint'].itertuples():
        pol='uniform' if t.rule=='uniform' else t.policy
        if t.experiment=='external':
            hist=pd.read_csv(DIR/'reviewed/estimates.csv').query('arm=="external" and population=="primary"')
        elif t.experiment=='recovered':
            hist=pd.read_csv(DIR/'recovered/losses.csv').groupby('policy',as_index=False)[S.METRIC].mean()
            if pol=='uniform':
                np.testing.assert_allclose([t.regret,t.hit],[.25,.5],rtol=0,atol=1.e-11)
                continue
        elif t.experiment=='calendar':
            hist=pd.read_csv(DIR/'calendar/estimates.csv').query('field=="archive"')
            hist=hist[hist.end==int(t.cutoff)]
        else:
            hist=pd.read_csv(ROOT/'events/means.csv')
        a=hist[hist.policy==pol]
        np.testing.assert_allclose([t.regret,t.hit],a[S.METRIC].to_numpy().ravel(),rtol=0,atol=1.e-10)
        n+=1
    print(keep,n,'baseline checks')
    print(primary_rows.pivot(index=['experiment','cutoff'],columns=['view','rule','policy'],values='regret').round(7).to_string())
    print(m[((m.policy=='leading')&(m.view==keep))].pivot(index=['experiment','cutoff'],columns='rule',values='regret').round(7))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--out',type=Path,required=True)
    with rdBase.BlockLogs(),threadpool_limits(1):
        run(*outside(),ap.parse_args().out)
