"""Worst repeat regret at fixed first reads. Site decisions, 21 time-screened menus.

A component is a zero-sum game. A row assigns signs to distinct products,
a column names one choice per menu. The scoring adversary sees probabilities,
never the realized recommendation. Each first reading stays fixed throughout.
"""
import argparse
from itertools import product
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from threadpoolctl import threadpool_limits
import engine
from solve import HERE, select, blocks, dump

TARGET=.02
WIDTHS=(0.,.001,.0025,.005,.01,.02,.025,.03,.04,.05,.075,.1)
POOL='matched_Ly_time'
def setup():
    src=HERE/'inputs'
    f=pd.read_csv(src/'slots.csv',dtype={'variant':str,'ly_hours':str},keep_default_na=False,float_precision='round_trip')
    x=pd.read_csv(src/'outcomes.csv')
    assert x.pair_id.tolist()==f.pair_id.tolist()
    y=x.centered_ticks.to_numpy()/100
    keys=list(zip(f.source,f.variant))
    assert len(set(zip(keys,y)))==len(set(keys))
    mu=f.prior.to_numpy()
    gram=np.loadtxt(src/'gram.csv',delimiter=',')+.125*np.eye(len(f))
    sigma=json.loads((src/'calibration.json').read_text())['sigma']
    parts={}
    for t,q,w in blocks(select(f)[POOL]):
        parts[t]=engine.assemble(q,w,keys,gram,mu,sigma)
    cells=pd.read_csv(HERE/'results/cells.csv',keep_default_na=False)
    cells=cells[(cells.pool==POOL) & (cells.radius==0)]
    ids=dict(zip(f.pair_id,f.index))
    programs={}
    for (mode,cap),rows in cells.groupby(['policy','cap']):
        reference=[]
        assert len(rows)==len(parts)==8
        for row in rows.sort_values('team').itertuples():
            bought={ids[i] for i in row.bought.split()}
            answer=[]
            for part in parts[row.team]:
                master=part[0][2][1]
                selected,=[d for chosen,_,d in part if set(chosen)==bought.intersection(master)]
                views,master,means,obs,A,D=selected
                pred=means.copy()
                if mode=='direct' and obs:
                    read=y[list(obs)]
                    pred+=A@(read[1:]-read[0]-D@means)
                probs=[]
                for m,index,weight,p in views:
                    if mode=='direct':
                        q=engine.primary(pred[index])
                    else:
                        q=p.copy()
                        seen=[i for i,j in enumerate(master[index]) if j in obs]
                        if seen:
                            j=max(seen,key=lambda k:y[m[k]])
                            for i in seen:
                                if y[m[i]]<y[m[j]]:
                                    q[j]+=p[i];q[i]=0.
                    probs.append(q)
                answer.append(np.array([np.prod(a) for a in product(*probs)]))
            reference.append(answer)
        programs[mode,cap]=(int(rows['items'].sum()),reference,rows.sort_values('team').regret.to_numpy())
    games=[]
    for t,team in parts.items():
        current=[]
        for part in team:
            views,master=part[0][2][:2]
            signs=np.array(list(product([-1,1],repeat=len(master))))
            # Column weights are the menu-weighted shares of the selected products.
            W=[]
            for actions in product(*(i for _,i,_,_ in views)):
                W.append(np.bincount(actions,weights=[v[2] for v in views],minlength=len(master)))
            current.append((y[master],signs,np.array(W).T))
        games.append(current)
    return games,programs

def matrices(games,r):
    def loss(x,s,w):
        utility=(x+r*s)@w
        return utility.max(axis=1,keepdims=True)-utility
    return [[loss(*g) for g in team] for team in games]

def ideal(L):
    # Primal recommendation, dual corner distribution. Check both inequalities.
    if L.max(axis=0).min()<1e-13:return 0.
    m,n=L.shape
    res=linprog(np.r_[np.zeros(n),1],A_ub=np.c_[L,-np.ones(m)],b_ub=np.zeros(m),
                A_eq=[np.r_[np.ones(n),0]],b_eq=[1],method='highs',
                options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
    assert res.success
    p=res.x[:n];q=-res.ineqlin.marginals
    assert min(p.min(),q.min())>=-1e-9 and max(abs(p.sum()-1),abs(q.sum()-1))<1e-9
    lo=(q@L).min();hi=(L@p).max()
    assert abs(hi-lo)<1e-9
    return (lo+hi)/2

def evaluate(M,decisions):
    if decisions is None:
        return np.array([sum(ideal(A) for A in team) for team in M])
    return np.array([sum(float((L@p).max()) for L,p in zip(team,pp,strict=True))
                     for team,pp in zip(M,decisions,strict=True)])

def metrics(z):
    return np.array([z.mean(),(z.sum()-z.min())/7])

def main(out):
    out.mkdir(parents=True,exist_ok=False)
    games,programs=setup()
    programs['full_minimax',42]=(42,None,None)
    rows=[];bounds=[];grid={r:matrices(games,r) for r in WIDTHS}
    for (mode,k),(n,decision,reported) in programs.items():
        head=dict(policy=mode,cap_per_team=k if decision is not None else '',items=n)
        for r,M in grid.items():
            z=evaluate(M,decision)
            if not r and decision is not None:
                np.testing.assert_allclose(z,reported,atol=1e-10,rtol=0)
            mean,drop=metrics(z)
            rows.append(dict(**head,half_width=r,worst_mean=mean,worst_omit_one=drop))
        for j,kind in enumerate(('mean','all_deletions')):
            def value(r):
                return metrics(evaluate(matrices(games,r),decision))[j]
            if value(0)>TARGET:
                bounds.append(dict(**head,criterion=kind,attained_at_zero=0))
                continue
            a,b=0.,.25
            assert value(b)>TARGET
            for _ in range(29):
                mid=(a+b)/2
                if value(mid)<=TARGET:a=mid
                else:b=mid
            assert value(a)<=TARGET<value(b)
            bounds.append(dict(**head,criterion=kind,attained_at_zero=1,low=a,high=b))
    profiles=pd.DataFrame(rows)
    for _,g in profiles.groupby('half_width'):
        for name in ('worst_mean','worst_omit_one'):
            assert g.iloc[-1][name]<=g[name].min()+1e-9
    cost=[]
    for r,g in profiles[profiles.policy!='full_minimax'].groupby('half_width'):
        for column in ('worst_mean','worst_omit_one'):
            feasible=g[g[column]<=TARGET].sort_values(['items',column,'cap_per_team','policy'])
            if feasible.empty:
                cost.append(dict(half_width=r,criterion=column,attained=0))
                continue
            row=feasible.iloc[0]
            cost.append(dict(half_width=r,criterion=column,attained=1,policy=row.policy,cap=row.cap_per_team,
                             items=row['items'],fee_scenario_CNY=800*row['items'],regret=row[column]))
    dump(pd.DataFrame(cost),out/'fee_scenarios.csv')
    dump(profiles,out/'repeat_profiles.csv')
    thresholds=pd.DataFrame(bounds)
    dump(thresholds,out/'repeat_thresholds.csv')
    print(thresholds[(thresholds.policy=='full_minimax')|((thresholds.policy.isin(['safe','direct']))&
          (thresholds.cap_per_team.isin([4,6])))].to_string(index=False))
    print('REPEAT_BOUND_OK 256 archived cells verified,',len(profiles),'profiles,',len(bounds),'threshold tests')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    with threadpool_limits(limits=1):main(p.parse_args().out)
