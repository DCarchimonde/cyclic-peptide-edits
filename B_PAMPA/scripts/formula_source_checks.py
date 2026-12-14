"""Exploratory source omissions with fixed local choices, plus pooled replanning."""
from argparse import ArgumentParser
from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from formula_decision import groups,kernel,plans
from direct_guarantee import protected
from budget_joint import probs

def run(a):
    manifest=pd.read_csv(a.frozen/'manifest.csv',float_precision='round_trip')
    x=manifest.merge(pd.read_csv(a.metadata),on=['source','group_id','pair_id'],validate='1:1')
    y=pd.read_csv(a.outcomes).set_index('pair_id',verify_integrity=True).y
    rows=[]
    src=pd.read_csv(a.results/'sources.csv').query('ordering=="forward" and radius==0.')
    size=x.groupby('source').size()
    for name,omit in [('all',[]),('omit_wang',['2021_Wang']),
                     ('omit_cooper',['2026_Cooper']),('omit_both',['2021_Wang','2026_Cooper']),
                     ('omit_fully_affordable',list(size[size==2].index))]:
        t=x[~x.source.isin(omit)].reset_index(drop=True)
        m,w=groups(t)
        cap=int(np.ceil(len(t)*.25))
        K=.75*kernel(t.variant_smiles)+.25*np.eye(len(t))
        for prior in ('kernel','flat'):
            mu=t[prior].values
            for policy,budget,criterion,ids in plans(m,w,list(t.variant_smiles),K,mu,0.):
                if budget!=cap:continue
                a0=src[(src.prior==prior)&(src.policy==policy)&~src.scope.isin(omit)]
                assert len(a0)==t.source.nunique()
                head=[name,prior,policy,len(a0),len(t)]
                rows.append([*head,'local',int(a0.budget.sum()),int(a0.cost.sum()),
                             *a0[['baseline','regret','gain','hit']].mean().tolist()])
                observed=y.loc[t.pair_id[list(ids)]].reindex(t.pair_id).values
                truth=y.loc[t.pair_id].values
                base=loss=hit=0.
                for j,weight in zip(m,w):
                    p=probs(mu[j])
                    q,gain=protected(p,observed[j],0.)
                    gaps=truth[j].max()-truth[j]
                    base+=weight*(p@gaps)
                    loss+=weight*(q@gaps)
                    hit+=weight*(q@(gaps<=1.e-7))
                    assert abs((p-q)@gaps-gain)<1.e-10
                rows.append([*head,'pooled',budget,len(ids),base,loss,base-loss,hit])
    out=pd.DataFrame(rows,columns=['subset','prior','policy','sources','n','scope','cap','cost','baseline','regret','gain','hit'])
    archived=pd.read_csv(a.results/'quarter.csv').query('ordering=="forward" and radius==0.')
    for label,suffix in [('all',''),('omit_cooper','_omit_cooper')]:
        test=out[out.subset==label].copy()
        test['scope']+=suffix
        both=test.merge(archived,on=['scope','prior','policy'],validate='1:1')
        assert len(both)==12
        for key in ('baseline','regret','gain','hit','cost'):
            assert (both[key+'_x']-both[key+'_y']).abs().max()<1.e-11
    out.to_csv(a.results/'posthoc_sources.csv',index=False,float_format='%.13g')
    print(out.query('prior=="kernel" and policy=="safe"').to_string(index=False))

if __name__=='__main__':
    p=ArgumentParser()
    for key in ('metadata','outcomes','frozen','results'):p.add_argument('--'+key,required=True,type=Path)
    if not __debug__:raise RuntimeError('Enable assertions')
    with threadpool_limits(1):run(p.parse_args())
