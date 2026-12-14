"""Post hoc exact optimizer tie analysis and independent score replay of the frozen schedules."""
from argparse import ArgumentParser
from pathlib import Path
import itertools as it
import json
import math
import numpy as np
import pandas as pd
from rdkit import Chem,DataStructs
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator

KEYS=['ordering','scope','prior','radius','policy','budget']
METRICS=['baseline','regret','gain','guaranteed','prior_hit','hit','changed']
NAMES=['safe','exposure','complete']
TIE=1.e-12


def scope_data(x,scope):
    if scope=='pooled':return x
    if scope in ('pooled_lite','pooled_swe'):return x[x.archive==scope.split('_')[-1]]
    if scope=='pooled_omit_cooper':return x[x.source!='2026_Cooper']
    return x[x.source==scope]


def assemble(x):
    n=x.groupby('source').group_id.nunique()
    return [(g,1./(len(n)*n[g.source.iloc[0]])) for _,g in x.groupby('group_id')]


def replay(x,plans,curves):
    records=plans.merge(curves,on=KEYS+['cost','n'],validate='1:1')
    assert len(records)==len(plans)==len(curves)==5688
    err=0.
    for scope,frame in records.groupby('scope'):
        groups=assemble(scope_data(x,scope))
        data=[]
        for g,w in groups:
            data.append((list(g.pair_id),g.y.to_numpy(),w,
                         {p:(g[p].max()-g[p].to_numpy()<=1.e-7) for p in ('kernel','flat')}))
        cache={}
        for t in frame.itertuples():
            ids=frozenset(t.bought.split())
            assert len(ids)==t.cost<=t.budget
            key=t.prior,t.radius,ids
            if key not in cache:
                value=np.zeros(len(METRICS))
                for labels,y,w,top in data:
                    selected=[i for i,k in enumerate(labels) if k in ids]
                    available=top[t.prior]
                    count=int(sum(available))
                    best=max(selected,key=lambda j:y[j]) if selected else None
                    moved=False
                    for j in np.flatnonzero(available):
                        switch=j in selected and y[j]+t.radius<y[best]-t.radius
                        h=best if switch else j
                        before=max(y)-y[j]
                        after=max(y)-y[h]
                        bound=max(0.,y[h]-y[j]-2*t.radius)
                        moved=moved or switch
                        value[:6]+=w/count*np.array([before,after,before-after,bound,before<=1.e-7,after<=1.e-7])
                    value[6]+=int(moved)
                cache[key]=value
            e=np.max(abs(cache[key]-np.array([getattr(t,k) for k in METRICS])))
            err=max(err,float(e))
    assert err<1.e-10,err
    return {'frozen_rows_checked':len(records),'max_absolute_error':err}


def menu_options(g,w,prior):
    """Re-evaluate local objectives with RDKit pairwise similarities and scalar normal CDF."""
    fp=GetMorganGenerator(radius=2,includeChirality=True,fpSize=2048)
    f=[fp.GetFingerprint(Chem.MolFromSmiles(s)) for s in g.variant_smiles]
    mu=g[prior].values
    y=g.y.values
    p=(mu.max()-mu<=1.e-7).astype(float)
    p/=sum(p)
    def gain(i,j):
        if i==j:return 0.
        u=DataStructs.TanimotoSimilarity(f[i],f[j])
        sd=.4*math.sqrt(2-1.5*u)
        gap=mu[j]-mu[i]
        z=gap/sd
        return sd*math.exp(-z*z/2)/math.sqrt(2*math.pi)+gap*.5*math.erfc(-z/math.sqrt(2))
    entries=[]
    for k in [0,*range(2,len(g)+1)]:
        for S in it.combinations(range(len(g)),k):
            safe=sum(p[i]*max(gain(i,j) for j in S) for i in S)
            exposure=sum(p[i] for i in S)
            complete=float(k==len(g))
            # Score a set separately. For zero radius, each observed option with
            # initial mass receives the value of the best measured outcome.
            after=y.copy()
            if S:after[list(S)]=max(y[list(S)])
            regret=p@(max(y)-after)
            hit=p@(max(y)-after<=1.e-7)
            entries.append((k,w*np.array([safe,exposure,complete,regret,hit])))
    return entries


def enumerate_schedules(x,cap,prior):
    # Keep all feasible additive totals including their multiplicities.
    states={0:np.zeros((1,5))}
    for g,w in assemble(x):
        next_states={}
        for used,rows in states.items():
            for k,s in menu_options(g,w,prior):
                if used+k<=cap:next_states.setdefault(used+k,[]).append(rows+s)
        states={c:np.concatenate(blocks) for c,blocks in next_states.items()}
    return states


def exact_ties(x,plans):
    records=[]
    for prior in ('kernel','flat'):
        for scope in ['pooled',*sorted(x.source.unique())]:
            frame=scope_data(x,scope)
            cap=10 if scope=='pooled' else max(2,math.ceil(len(frame)/4))
            states=enumerate_schedules(frame,cap,prior)
            for i,policy in enumerate(NAMES):
                optimum=max(rows[:,i].max() for rows in states.values())
                cost=min(c for c,rows in states.items() if rows[:,i].max()>=optimum-TIE)
                z=states[cost]
                ties=z[z[:,i]>=optimum-TIE]
                reference=plans[(plans.scope==scope)&(plans.prior==prior)&(plans.budget==cap)&
                                (plans.radius==0)&(plans.policy==policy)]
                assert len(reference)==2 and reference.cost.eq(cost).all()
                assert abs(reference.criterion-optimum).max()<2.e-12
                records.append((scope,prior,policy,cap,cost,sum(map(len,states.values())),len(ties),
                                ties[:,3].mean(),ties[:,3].min(),ties[:,3].max(),ties[:,4].mean(),
                                ties[:,4].min(),ties[:,4].max()))
    result=pd.DataFrame(records,columns=['scope','prior','policy','budget','cost','feasible','optimal',
        'regret_mean','regret_min','regret_max','hit_mean','hit_min','hit_max'])
    summary=[]
    for (prior,policy),g in result[result.scope!='pooled'].groupby(['prior','policy']):
        # Uniform over the Cartesian product of the independent local maximizers.
        summary.append(['local',prior,policy,g.budget.sum(),g.cost.sum(),math.prod(g.feasible),
                        math.prod(g.optimal),*g.iloc[:,7:].mean().tolist()])
    return pd.concat([pd.DataFrame(summary,columns=result.columns),result])


def run(a):
    x=pd.read_csv(a.frozen/'manifest.csv',float_precision='round_trip')
    x=x.merge(pd.read_csv(a.metadata),on=['pair_id','source','group_id'],validate='1:1')
    x=x.merge(pd.read_csv(a.outcomes),on='pair_id',validate='1:1')
    assert len(x)==40
    plans=pd.read_csv(a.frozen/'plans.csv',keep_default_na=False)
    curves=pd.read_csv(a.results/'curves.csv')
    audit=replay(x,plans,curves)
    t=exact_ties(x,plans)
    t.to_csv(a.results/'ties.csv',index=False,float_format='%.13g')
    (a.results/'independent.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(audit)
    print(t[t.scope.isin(['local','pooled'])].to_string(index=False))


if __name__=='__main__':
    p=ArgumentParser()
    for key in ('metadata','outcomes','frozen','results'):p.add_argument('--'+key,required=True,type=Path)
    if not __debug__:raise RuntimeError('Enable assertions')
    run(p.parse_args())
