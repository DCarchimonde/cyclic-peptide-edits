"""Retrospective calendar split after the source review. All feasible year boundaries."""
from argparse import ArgumentParser
from pathlib import Path
import pandas as pd
import numpy as np
from rdkit import rdBase
from threadpoolctl import threadpool_limits
from recovered_query import recover,primary,L,S,pa
from source_sensitivity import precision


def run(out):
    x=S.check()
    x=x[~x.source.isin(primary.EXCLUDE)].reset_index(drop=True)
    t,y,_=recover()
    data=pd.concat([x,t],ignore_index=True)
    year=data.source.str[:4].astype(int)
    first=year.groupby(data.cluster).transform('min')
    k,s,h=L.matrices(data)
    design=[];log=[];splits=[];baselines=[]
    rng=np.random.default_rng(S.SEED)
    # Generate one schedule per cutoff using all future query menus together.
    for end in sorted(year.unique())[:-1]:
        ref=data[year<=end]
        q=data[first>end]
        bins=ref[ref.groupby('group_id').pair_id.transform('size')==2]
        n=bins.backbone.nunique()
        accepted=bool(len(q) and n>=8)
        splits.append(dict(end=end,binary=bins.group_id.nunique(),backbones=n,flat=bins.flat.nunique(),
                       future_sources='|'.join(sorted(q.source.unique())),future_menus=q.group_id.nunique(),
                       future_teams=q.cluster.nunique(),excluded_later='|'.join(sorted(set(data[year>end].source)-set(q.source))),
                       feasible=accepted))
        if not accepted:
            continue
        assert not any(L.separation(ref,q).values()) and set(ref.cluster).isdisjoint(q.cluster)
        plans,a,pairs=L.choices(k,s,h,ref,L.menus(q),data,plus=True)
        bb=data.loc[pairs[:,0],'backbone'].to_numpy()
        extra,fixed,_=primary.oracle(k,s,h,L.menus(q),pairs,a,bb,plans)
        plans.update(extra)
        draws=[primary.random_order(rng,pairs,bb,8) for _ in range(S.N)]
        baselines.append((end,q,draws))
        for stage in range(1,9):
            all_orders={p:order[:stage] for p,order in plans.items()}
            all_orders['D_fixed']=fixed[stage-1]
            for p,order in all_orders.items():
                assert len(set(data.backbone.values[order[:,0]]))==stage
                assert set(order.ravel())<=set(ref.index)
                for position,(l,r) in enumerate(order,1):
                    design.append(dict(end=end,policy=p,cost=2*stage,slot=position,source=data.source[l],
                                       left=data.pair_id[l],right=data.pair_id[r],coefficient=a))
                log.append((end,q,p,stage,order))
    truth=S.observed(x)
    records=[]
    for field,score in [('archive',truth),('precision',precision(x,truth))]:
        values=np.r_[score,y]
        for end,q,p,stage,order in log:
            a,b=order.T
            z=pa.decode(k,order,values[a]-values[b],q.index.to_numpy())
            np.testing.assert_allclose(z,primary.predict(k,q.index.to_numpy(),[order],values)[:,0],atol=1e-10,rtol=0)
            for ix in L.menus(q.reset_index(drop=True)):
                g=q.iloc[ix]
                win=np.abs(z[ix]-z[ix].max())<=1.e-7
                gap=values[g.index].max()-values[g.index]
                r=g.iloc[0]
                records.append(dict(end=end,field=field,policy=p,cost=stage*2,cluster=r.cluster,
                                    source=r.source,backbone=r.backbone,group_id=r.group_id,
                                    regret=gap[win].mean(),hit=(gap[win]<=1e-7).mean()))
        for end,q,draws in baselines:
            for stage in range(1,9):
                preds=primary.predict(k,q.index.to_numpy(),[d[:stage] for d in draws],values)
                for ix in L.menus(q.reset_index(drop=True)):
                    g=q.iloc[ix]
                    r=g.iloc[0]
                    gap=values[g.index].max()-values[g.index]
                    winners=np.abs(preds[ix]-preds[ix].max(axis=0))<=1.e-7
                    random=(winners/winners.sum(axis=0)).mean(axis=1)
                    for p,w in [('random',random),('uniform',np.ones(len(g))/len(g))]:
                        records.append(dict(end=end,field=field,policy=p,cost=stage*2,cluster=r.cluster,
                                      source=r.source,backbone=r.backbone,group_id=r.group_id,
                                      regret=w@gap,hit=w@(gap<=1e-7)))
    df=pd.DataFrame(records)
    keys=['end','field','policy']
    team=S.reduce(df,c=keys)
    estimates=team.groupby(keys,as_index=False)[S.METRIC].mean()
    budget=S.reduce(df,c=keys+['cost']).groupby(keys+['cost'],as_index=False)[S.METRIC].mean()
    out.mkdir(parents=True,exist_ok=True)
    for key,val in [('eligibility',splits),('orders',design),('panels',df),('teams',team),('estimates',estimates),('budgets',budget)]:
        pd.DataFrame(val).to_csv(out/(key+'.csv'),index=False,float_format='%.12g')
    print(estimates.round(6).to_string(index=False))


if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('--out',required=True,type=Path)
    with rdBase.BlockLogs(),threadpool_limits(limits=1):
        run(ap.parse_args().out)
