"""Separate checks on the expected gains, stopping bound and recorded orders."""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import quad
import run as r

def payoff(part,v,j):
    gross=0.
    for g in part.groups:
        selected=[i for i in g.items if i in j]
        for a,p in zip(g.items,g.p):
            if a in j:gross+=g.weight*p*(max(v[i] for i in selected)-v[a])
    return gross

def test_math():
    rng=np.random.default_rng(213879)
    # Independent quadrature of upper envelopes, including duplicate slopes.
    for k in range(2,10):
        for rep in range(8):
            a,b=rng.normal(size=(2,k))
            if rep%2:b[1]=b[0]
            intersections=[(a[j]-a[i])/(b[i]-b[j]) for i,j in r.combinations(range(k),2) if b[i]!=b[j]]
            z=quad(lambda t:(np.max(a+b*t)-a.max())*np.exp(-t*t/2)/np.sqrt(2*np.pi),-12,12,
                   points=[v for v in intersections if -12<v<12],epsabs=1e-10,limit=200)[0]
            assert abs(r.emax(a,b)-z)<1e-8
    # Enumerate every possible continuation subset in finite, correlated worlds.
    for n in range(3,8):
        for rep in range(8):
            groups=[r.Group(str(k),str(k),g,rng.dirichlet(np.ones(len(g))),rng.random()) for k,g in enumerate(
                    [np.arange(n),np.arange(n-1),np.arange(1,n)])]
            comp=r.Component(tuple(range(n)),groups,np.zeros(n),np.eye(n),())
            values=rng.normal(size=(12,n))
            worlds=rng.dirichlet(np.ones(len(values)))
            for seen in [0,*range(2,n)]:
                values[:,:seen]=values[0,:seen]
                obs=dict(enumerate(values[0,:seen]))
                mat=np.einsum('l,lij->ij',worlds,np.maximum(0,values[:,None,:]-values[:,:,None]))
                bd=r.value_bound(comp,obs,mat)
                for size in range(1,n-seen+1):
                    for act in r.combinations(range(seen,n),size):
                        gain=worlds@np.array([payoff(comp,v,set(obs).union(act))-payoff(comp,v,obs) for v in values])
                        assert -1e-10<=gain<=bd+1e-10
                        if size==(1 if seen else 2):
                            assert abs(gain-r.protected_marginal(comp,obs,act,mat))<1.e-10
    # Altering unseen outcomes or translating a whole component must preserve the path.
    group=r.Group('a','a',np.arange(5),np.array([1.,0.,0.,0.,0.]),1.)
    part=r.Component(tuple(range(5)),[group],rng.normal(size=5),np.eye(5),tuple(r.combinations(range(5),2)))
    for policy in r.POLICIES:
        def test(x):
            return r.path([part],lambda ids:x[list(ids)],policy,4)[1]
        x=rng.normal(size=5)
        path=test(x)
        assert path==test(x+12)
        for i in set(range(5))-set(path):x[i]=1.e4
        assert path==test(x)
        if policy in ('lower_bound','zero_innovation','diverse'):
            assert path==test(rng.normal(size=5))

def audit(out,macro):
    test_math()
    profiles=pd.read_csv(out/'profiles.csv')
    trace=json.loads((out/'traces.json').read_text())
    bellman=pd.read_csv(out/'bellman.csv')
    orders=json.loads((out/'bellman_orders.json').read_text())
    assert len(trace)==len(profiles) and len(orders)==len(bellman)
    studies={(s.name,s.team):s for s in r.studies(macro)}
    assert set(studies)==set(zip(profiles.study,profiles.team))
    worst=0.
    for tab,paths,field in [(profiles,trace,'steps'),(bellman,orders,'orders')]:
        for row,plan in zip(tab.itertuples(),paths):
            st=studies[row.study,getattr(row,'team','all')]
            parts=st.parts if field=='steps' else [p for p in st.parts if len(p.ids)<=3]
            for col in set(plan)-{field}:assert getattr(row,col)==plan[col]
            chosen=[k for step in plan[field] for k in step]
            assert len(chosen)==row.reads==len(set(chosen))
            if getattr(row,'rule','')=='cap':assert len(chosen)==min(row.cap,len(st.answer))
            if getattr(row,'rule','')=='certified' and row.reads<row.cap:assert row.stopping_bound<=row.price+1e-10
            chosen=set(chosen)
            assert chosen.issubset(st.answer)
            n=0;loss=0.
            for item in parts:
                v=[st.answer[i] for i in item.ids]
                got={j for j,k in enumerate(item.ids) if k in chosen}
                assert len(got)!=1
                n+=len(item.groups)
                loss+=sum(g.weight*(max(v[i] for i in g.items)-sum(v[i]*p for i,p in zip(g.items,g.p))) for g in item.groups)
                loss-=payoff(item,v,got)
            worst=max(worst,abs(loss/n-row.loss),abs((loss+row.price*row.reads)/n-row.penalized_loss))
    assert worst<1e-10
    gain=bellman.pivot(index=['study','price'],columns='policy',values='expected_net_improvement')
    assert np.all(gain.optional>=gain.fixed-1.e-8)
    print('Verified',len(profiles),'sequential schedules and',len(bellman),'priced policies. Max discrepancy',worst)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--macro',type=Path)
    a=p.parse_args()
    if not __debug__:raise SystemExit('Enable assertions')
    with r.rdBase.BlockLogs(),r.threadpool_limits(limits=1):
        audit(a.out,a.macro)
