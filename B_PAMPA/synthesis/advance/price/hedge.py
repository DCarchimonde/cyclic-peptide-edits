"""Certified worst-repeat-risk hedging after buying only some first readings."""
from pathlib import Path
import sys,argparse,json,hashlib
from itertools import product
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent
S=HERE.parents[1]
sys.path.insert(0,str(S/'reference'))
import replay as R
sys.path.insert(0,str(S/'transductive'))
import design as D

RADII=(0,.005,.01,.02,.025,.03,.04,.045,.05,.055,.06,.075)
def lp(c,A=None,b=None,E=None,d=None,bounds=(0,None)):
    t=linprog(c,A,b,E,d,bounds=bounds,method='highs',
              options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    assert t.success,t.message
    check=t.ineqlin.marginals@t.ineqlin.residual+t.eqlin.marginals@t.eqlin.residual
    assert abs(check)<1e-7
    return t

def corners(n):
    return np.asarray(list(product((-1,1),repeat=n)))
def risk(A,q,x,r):
    return float(np.max((A-q)@x+r*np.abs(A-q).sum(axis=1)))
def check_risk(A,q,x,r):
    # Independent direct maximization over corners, each product signed only once.
    return float(np.max((x+r*corners(len(x)))@(A-q).T))

def hedge(A,q0,seen,x,r):
    # Only paid differences enter x, with zeros for unmeasured entries.
    n,d=A.shape
    unseen=np.flatnonzero(~seen)
    assert np.all(x[unseen]==0.)
    if not seen.any() or not r:
        return q0.copy(),0.,None
    E=np.vstack((np.ones(n),A[:,unseen].T))
    target=np.r_[1.,q0[unseen]]
    c0=(A-q0)@x+r*np.abs(A-q0).sum(axis=1)
    # h[k] is a concave roof of the baseline over the unread coordinates.
    if len(unseen):
        h=np.array([-lp(-c0,E=E,d=E[:,i]).fun for i in range(n)])
    else:
        h=np.full(n,c0.max())
    # Minimize the largest excess over that roof, then maximize the paid value.
    alt=x+r*corners(d)
    C=alt@A.T
    B=np.column_stack([-C,-np.ones(len(C))])
    v=np.min(h-C,axis=1)
    rr=lp(np.r_[np.zeros(n),1.],B,v,np.column_stack((E,np.zeros(len(E)))),target,
          [(0,None)]*n+[(None,None)])
    bound=rr.fun
    assert bound<1.e-8
    # Double-check strong duality, including free risk variable.
    dual=v@rr.ineqlin.marginals+target@rr.eqlin.marginals
    assert abs(dual-bound)<1.e-7
    pi=lp(-A@x,-C,v+bound,E,target).x
    q=pi@A
    assert min(pi)>=-1e-8 and abs(sum(pi)-1)<1e-8
    assert np.max(abs(q[unseen]-q0[unseen]),initial=0)<1e-8
    c=(A-q)@x+r*np.abs(A-q).sum(axis=1)
    assert abs(np.max(c-h)-bound)<1e-7
    # Recover one adverse completion in the original (unbounded) primal.
    k=(c-h).argmax()
    witness=lp(np.r_[np.zeros(len(unseen)),1.],
               np.column_stack((A[:,unseen]-A[k,unseen],-np.ones(n))),-c0,
               bounds=(None,None))
    z=x.copy()
    z[unseen]=witness.x[:-1]
    assert abs(check_risk(A,q,z,r)-check_risk(A,q0,z,r)-bound)<1.e-7
    if seen.all() and d==2 and n==2:
        u=np.argmax(A@x);delta=np.ptp(A@x)/np.sum(A[0])
        leader=(A[u].argmax())
        prob=min(1.,.5+delta/(4*r))
        assert abs(q[leader]/sum(q)-prob)<1e-7
    return q,bound,pi

def policies(f,C):
    folds={g.team:g for g in R.folds(f,C,'drop_mixed','NH')}
    for name,group in folds.items():
        for cap in range(2,17,2):
            for mode in ('V','KG'):
                yield group,cap,mode,None
    schedules=HERE/'plans.json'
    assert hashlib.sha256(schedules.read_bytes()).hexdigest()=='939c48f73b6595485b443e52036215dca7cb93856207d5573caccb875e59bb33'
    for allocation in json.loads(schedules.read_text())['plans']:
        budget=allocation['budget']
        assert sum(map(len,allocation['by_team'].values()))==allocation['spent']<=budget
        for name,group in folds.items():
            yield group,budget,'pool',tuple(allocation['by_team'][name])

def solve(g,cap,mode,read):
    path=R.sequence(g,'joint',mode,cap,1,read.buy,read.check)
    mu,left,nr,nt=path[-1][:4]
    assert nr==0 and nt==cap-left
    ids={i for rec in path[:-1] for i in [rec[4].a,rec[4].b]}
    assert len(ids)==nt
    return mu,tuple(sorted(ids))

def decision(g,part,mu):
    assignments=[]
    ps=[]
    for _,z,w in g.menus:
        if not set(z).intersection(part):continue
        assert set(z).issubset(part)
        fav=mu[z]>=max(mu[z])-1.e-7
        ps.append(fav/fav.sum())
        assignments.append([w*np.eye(len(part))[part.index(k)] for k in z])
    A=np.array([np.sum(c,axis=0) for c in product(*assignments)])
    mix=np.array([np.prod(c) for c in product(*ps)])
    q=mix@A
    return A,q

def main(out):
    out.mkdir(exist_ok=True,parents=True)
    f,C=R.load()
    records=[]
    comp_rows=[]
    log=[]
    cache={}
    # This array is accessible in planning only through the paid reader.
    source=pd.read_csv(R.INP/'outcomes.csv')
    assert list(f.pair_id)==list(source.pair_id)
    y=source.centered_ticks.to_numpy()/100.
    for g,cap,mode,pooled in policies(f,C):
        if mode=='pool':
            ids=pooled
        else:
            mu,ids=solve(g,cap,mode,R.Reader(g,cap,1,'joint',y))
        # Re-run with unavailable values redacted, including other teams.
        masked=np.full(len(y),np.nan)
        masked[list(ids)]=y[list(ids)]
        if mode=='pool':
            m2=D.predict(g,ids,R.Reader(g,cap,1,'direct',masked))
        else:
            m2,p2=solve(g,cap,mode,R.Reader(g,cap,1,'joint',masked))
            assert p2==ids and np.max(abs(mu-m2))<1e-10
        for rad in RADII:
            rows=[]
            for comp,part in enumerate(g.parts):
                ik=list(part)
                A,q0=decision(g,part,m2)
                x=np.zeros(len(part))
                seen=np.isfinite(masked[ik])
                if seen.any():
                    # Discard absolute levels. Every paid difference equals a posterior difference.
                    x[seen]=masked[ik][seen]-masked[ik][seen][0]
                    assert np.allclose(x[seen],m2[ik][seen]-m2[ik][seen][0],rtol=0,atol=1e-10)
                key=(g.team,comp,rad,tuple(q0),tuple(seen),tuple(x))
                if key not in cache:
                    cache[key]=hedge(A,q0,seen,x,rad)
                q,bound,pi=cache[key]
                rows.append((ik,A,q0,q,bound,seen))
                log.append(dict(team=g.team,cap=cap,mode=mode,r=rad,component=comp,
                                ids=' '.join(map(str,ik)),paid=' '.join(map(str,np.array(ik)[seen])),
                                baseline=' '.join('%.13g'%a for a in q0),
                                hedge=' '.join('%.13g'%a for a in q),
                                lottery='same' if pi is None else ' '.join('%.13g'%a for a in pi),
                                certified=bound))
            records.append((g.team,mode,cap,rad,len(ids),rows))
    def write(x,name):
        t=pd.DataFrame(x)
        t.to_csv(out/(name+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
        return t
    write([a for a in log if a['mode']!='pool' or a['certified'] < -1.e-10],'choices')
    # Evaluation on hidden first values, with a separate adversarial repeat.
    for team,mode,cap,r,n,rows in records:
        for i,(ik,A,q0,q,bound,seen) in enumerate(rows):
            baseline=risk(A,q0,y[ik],r)
            new=check_risk(A,q,y[ik],r)
            assert abs(new-risk(A,q,y[ik],r))<1e-8 and new-baseline<=bound+1e-8
            point0=risk(A,q0,y[ik],0)
            point=risk(A,q,y[ik],0)
            assert abs(point-point0-(q0[seen]-q[seen])@y[ik][seen])<1e-8
            comp_rows.append(dict(team=team,mode=mode,cap=cap,r=r,n=n,component=i,
                         complete=int(seen.all()),changed=int(sum(abs(q0-q))>1.e-8),
                         point0=point0,point=point,baseline=baseline,hedge=new,safe_gain=-bound))
    t=pd.DataFrame(comp_rows)
    keys=['team','mode','cap','r','n']
    u=t.groupby(keys,as_index=False)[['changed','point0','point','baseline','hedge','safe_gain']].sum()
    write(u,'teams')
    summary=[]
    for (mode,cap,r),part in u.groupby(['mode','cap','r']):
        assert len(part)==8
        row=dict(mode=mode,cap=cap,r=r,products=part.n.sum(),changed_components=part.changed.sum())
        for variant in ['point0','point','baseline','hedge','safe_gain']:
            v=part[variant]
            row[variant]=v.mean()
            if variant!='safe_gain':row[variant+'_omit']=(v.sum()-v.min())/7
        summary.append(row)
    df=write(summary,'summary')
    old=pd.read_csv(S/'geometry/out/price.csv')
    joined=old.merge(df,left_on=['mode','cap','repeat_radius'],right_on=['mode','cap','r'])
    assert len(joined)==len(old) and max(abs(joined.omission-joined.baseline_omit))<1.e-9
    print('Independent component LP instances (including trivial):',len(cache))
    print('Team-cap cells:',len(u),' changed partial:',len(t[(t.complete==0)&(t.changed>0)]))
    print(df.query('mode=="V" and r in [0.05,0.055]').to_string(index=False))
    counts=[]
    for (pooled,radius),dk in df.groupby([df['mode']=='pool','r']):
        for variant in ['baseline','hedge']:
            key=variant+'_omit'
            sub=dk[dk[key]<=.02000000001].sort_values(['products',key,'mode'])
            failed=dk[dk[key]>.02000000001]
            always='' if not pooled or (len(failed) and failed.cap.max()==42) else (failed.cap.max()+1 if len(failed) else 0)
            counts.append(dict(pooled=pooled,r=radius,rule=variant,all_higher=always,items='' if not len(sub) else sub.iloc[0].products,
                               mode='' if not len(sub) else sub.iloc[0]['mode'],
                               omission='' if not len(sub) else '%.12g'%sub.iloc[0][key]))
    print(write(counts,'cost').to_string(index=False))
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--out',type=Path,required=True)
    with threadpool_limits(1):
        main(a.parse_args().out)
