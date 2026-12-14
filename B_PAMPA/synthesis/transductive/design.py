"""Finite direct designs. See transductive.tex for the admissible action set."""
import sys
import math
import json
import argparse
from pathlib import Path
from itertools import combinations,product
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'reference'))
import replay as r

def subsets(part):
    return [q for k in range(len(part)+1) if k!=1 for q in combinations(part,k)]

def enumerate_panels(fold):
    for assignment in product(*(subsets(part) for part in fold.parts)):
        bought = tuple(sorted(i for q in assignment for i in q))
        if len(bought)<=16:
            yield bought

def contrasts(fold,bought):
    rows=[]
    for part in fold.parts:
        ids=sorted(set(bought).intersection(part))
        assert len(ids)!=1
        if ids:
            rows.extend((i,ids[0]) for i in ids[1:])
    return rows

def design(fold,bought):
    # All paid contrasts condition all target products, using one anchor per component.
    C=fold.cov
    edges=contrasts(fold,bought)
    if edges:
        u,v=np.asarray(edges).T
        R=np.eye(len(C))[u]-np.eye(len(C))[v]
        D=np.linalg.solve(R@C@R.T,R@C).T
        P=C-D@(R@C)
    else:
        P=C
    i,j,w=fold.contrasts
    residual=P[i,i]+P[j,j]-2*P[i,j]
    assert residual.min()>-1e-10
    residual=residual.clip(min=0)
    # Independently condition sequentially with a different anchor.
    Q=C.copy()
    for part in fold.parts:
        idx=sorted(set(bought).intersection(part))
        for a,b in zip(idx,idx[1:]):
            cross=Q[:,a]-Q[:,b]
            Q-=np.outer(cross,cross)/(cross[a]-cross[b])
    error=abs(Q-P).max()
    assert error<1e-10
    return dict(bought=bought,n=len(bought),G=max(residual),V=w@residual,error=error)

def greedy(fold,cap):
    ids=set()
    while True:
        opts=list(r.actions(fold,'direct',cap-len(ids),1,ids,set()))
        if not opts: break
        scores=[]
        for a in opts:
            test=tuple(sorted(ids.union([a.a,a.b])))
            # Independent calculation by brute-force decreases.
            scores.append((design(fold,tuple(sorted(ids)))['V']-design(fold,test)['V'])/a.bill)
        a=opts[int(np.argmax(np.round(scores,14)))]
        ids.update([a.a,a.b])
    return tuple(sorted(ids))

def schedule(fold):
    panels={p:design(fold,p) for p in enumerate_panels(fold)}
    # Verify count by the component generating polynomial.
    counts=np.array([1])
    for part in fold.parts:
        counts=np.convolve(counts,[math.comb(len(part),k) if k!=1 else 0 for k in range(len(part)+1)])
    assert len(panels)==sum(counts[:17])
    plans=[]
    for cap in range(2,17,2):
        feasible=[d for d in panels.values() if d['n']<=cap]
        for rule,other in [('G','V'),('V','G'),('greedy','G')]:
            if rule=='greedy':
                p=panels[greedy(fold,cap)]
                ties=1
                gap=0.
            else:
                optimum=min(x[rule] for x in feasible)
                close=[x for x in feasible if x[rule]<=optimum+1e-12]
                # When the maximum is controlled by an untouched bottleneck,
                # minimize mean variance before resorting to a label-free ID.
                secondary=min(x[other] for x in close)
                p=min([x for x in close if x[other]<=secondary+1e-12],
                      key=lambda x:(x['n'],x['bought']))
                ties=len(close)
                gap=p[rule]-optimum
            assert gap<=1.001e-12 and len(p['bought'])<=cap
            plans.append(dict(team=fold.team,cap=cap,rule=rule,panels=len(feasible),primary_ties=ties,
                              objective_gap=gap,**p))
    return plans,len(panels),max(x['error'] for x in panels.values())

def predict(fold,bought,read):
    # Use exactly the parent study's Gaussian model and reader.
    C=fold.cov
    mu=fold.mean
    for i,j in contrasts(fold,bought):
        bill=1 if fold.prod[j] in read._purchased else 2
        obs=read.buy(r.Action('T',i,j,bill,''))
        cross=C[:,i]-C[:,j]
        d=cross[i]-cross[j]
        mu=mu+cross*((obs-mu[i]+mu[j])/d)
        C=C-np.outer(cross,cross)/d
    read.check(mu,C)
    assert len(bought)==read.spent
    return mu

def main(out):
    out.mkdir(exist_ok=True,parents=True)
    f,C=r.load()
    folds={q.team:q for q in r.folds(f,C,'drop_mixed','NH')}
    plans=[]
    counts={}
    errors=[]
    for team,fold in folds.items():
        seq,n,e=schedule(fold)
        plans.extend(seq)
        counts[team]=n
        errors.append(e)
    df=pd.DataFrame(plans)
    df['products']=[' '.join(f.pair_id[list(p)]) for p in df.bought]
    df=df.drop(columns=['bought'])
    def save(table,stem):
        table.to_csv(out/(stem+'.csv'),index=False,float_format='%.13g',lineterminator='\n')
    save(df,'plans')
    # Labels first accessed once each policy has a fixed assignment for every cap.
    y=pd.read_csv(r.INP/'outcomes.csv')
    assert list(f.pair_id)==list(y.pair_id)
    truth=y.centered_ticks.to_numpy()/100.
    decisions=[]
    for row in plans:
        fold=folds[row['team']]
        masked=np.full(len(f),np.nan)
        ids=list(row['bought'])
        masked[ids]=truth[ids]
        rd=r.Reader(fold,row['cap'],1,'direct',masked)
        mu=predict(fold,row['bought'],rd)
        decisions.append(r.evaluate(fold,mu,truth))
    df['regret'],df['hit']=zip(*decisions)
    archived=pd.read_csv(HERE.parent/'reference/results/cells.csv').query(
        "pool=='drop_mixed' and prior=='NH' and price==1 and policy=='direct_V'")
    verify=df[df.rule=='greedy'].merge(archived,on=['team','cap'],validate='one_to_one')
    assert len(verify)==64
    assert (verify.n==verify.spend).all()
    for k in ['regret','hit']:
        assert np.max(abs(verify[k+'_x']-verify[k+'_y']))<1e-11
    # Confirm exact panel identities, counts and criterion dominance before reporting.
    pp=df.pivot(index=['team','cap'],columns='rule',values='products')
    assert (pp.V==pp.greedy).all() and (pp.G!=pp.V).sum()==9
    for criterion in ['G','V']:
        val=df.pivot(index=['team','cap'],columns='rule',values=criterion)
        assert (val[criterion]-val.min(axis=1)).max()<1.01e-12
    cols=['n','G','V','regret','hit']
    summary=df.groupby('rule')[cols].mean().reset_index()
    teams=df.groupby(['team','rule'])[cols].mean().reset_index()
    budgets=df.groupby(['cap','rule'])[cols].mean().reset_index()
    for name,table in [('cells',df),('teams',teams),('budgets',budgets),('summary',summary)]:
        save(table,name)
    print(summary.to_string(index=False))
    for name in ['regret','n']:
        print(teams.pivot(index='team',columns='rule',values=name))
    print(df.groupby('rule').primary_ties.apply(lambda s:(s>1).sum()))
    details={'distinct_panels':counts,'total':sum(counts.values()),'max_cov_error':float(max(errors)),
             'panels_over_caps':int(df[df.rule=='G'].panels.sum()),'greedy_cells_checked':64,'G_differs_from_V':int((pp.G!=pp.V).sum()),
             'V_matches_greedy':int((pp.V==pp.greedy).sum())}
    print(details)
    (out/'checks.json').write_text(json.dumps(details,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    with threadpool_limits(1):
        main(p.parse_args().out)
