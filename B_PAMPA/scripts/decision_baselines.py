"""Retrospective reference-only comparators using the original option kernel.

Use the six historical files listed in EXTERNAL_VALIDATION.md, run from B_PAMPA.
The design functions receive Gram arrays and group IDs, not query measurements.
Only the sequential knowledge gradient calls a paid-difference oracle.
"""
from argparse import ArgumentParser
from itertools import combinations, permutations
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.special import ndtr
from scipy.integrate import quad
from threadpoolctl import threadpool_limits

STATIC=('G_nested','V_nested','pair_gain_nested')
KEY=['experiment','cutoff','policy']
RIDGE=.25
ROOT2PI=np.sqrt(2*np.pi)


def gaussian_value(a,b):
    """E max_i(a_i+b_i Z) - max_i a_i for standard normal Z.

    Construct the upper envelope in increasing slope order. On each segment
    boundary the slope increases by a nonnegative jump. Integration of the
    hinge minus its value at zero avoids subtracting two similar maxima.
    """
    hull=[]
    for j in np.argsort(b,kind='stable'):
        m,c=b[j],a[j]
        if hull and m==hull[-1][0]:
            if c<=hull[-1][1]:continue
            hull.pop()
        while hull:
            v=(hull[-1][1]-c)/(m-hull[-1][0])
            if v>hull[-1][2]:break
            hull.pop()
        hull.append((m,c,v if hull else -np.inf))
    result=0.
    for i in range(1,len(hull)):
        slope,_,knot=hull[i]
        t=abs(knot)
        if t<38.:
            result+=(slope-hull[i-1][0])*max(0.,np.exp(-.5*t*t)/ROOT2PI-t*ndtr(-t))
    return result


def criteria(A,D,v,w,j):
    """Maximize three criteria. j lists alternative subsets of common size."""
    cross=D.T[j]
    proj=np.sum(cross*np.linalg.solve(A[j[:,:,None],j[:,None,:]],cross),axis=1)
    assert np.min(proj)>-1.e-10 and np.min(v-proj)>-1.e-10
    return np.vstack([-np.max(v-proj,axis=1),-(v-proj)@w,
                       np.sqrt(np.maximum(proj,0.))@w/ROOT2PI])


def optimize(A,D,v,w,group,k):
    """Exact cumulative-prefix designs by dynamic programming, plus greedy G,V."""
    n=len(group)
    if not (1<=k<=len(np.unique(group))<=n<=20):raise ValueError('pool size')
    bit=1<<np.arange(n,dtype=np.int64)
    best=np.full((3,1<<n),-np.inf)
    prev=np.full((3,1<<n),-1,dtype=np.int8)
    best[:,0]=0
    _,bb=np.unique(group,return_inverse=True)
    visits=0
    greedy=[[],[]]
    for length in range(1,k+1):
        for a,x in enumerate(greedy):
            possible=np.flatnonzero(~np.isin(bb,bb[x]))
            trials=np.asarray([x+[h] for h in possible])
            score=criteria(A,D,v,w,trials)[a]
            x.append(possible[np.argmax(np.round(score,14))])
        j=np.fromiter((z for s in combinations(range(n),length) for z in s),dtype=np.int16).reshape(-1,length)
        ok=np.all(np.diff(np.sort(bb[j],axis=1),axis=1)>0,axis=1)
        masks=[]
        for block in np.array_split(j[ok],max(1,(int(ok.sum())+2047)//2048)):
            mask=bit[block].sum(axis=1)
            parent=mask[:,None]^bit[block]
            masks.append(mask)
            visits+=len(mask)
            for a,s in enumerate(criteria(A,D,v,w,block)):
                prior=best[a,parent]
                last=prior.argmax(axis=1)
                prev[a,mask]=block[np.arange(len(mask)),last]
                best[a,mask]=prior[np.arange(len(mask)),last]+s
    options=np.concatenate(masks)
    result={'G_greedy':np.asarray(greedy[0]),'V_greedy':np.asarray(greedy[1])}
    optima=[]
    for a,name in enumerate(STATIC):
        mask=options[best[a,options].argmax()]
        optima.append(best[a,mask])
        seq=[]
        while mask:
            last=prev[a,mask]
            assert last>=0
            seq.append(last)
            mask^=bit[last]
        result[name]=np.asarray(seq[::-1],int)
    return result,visits,np.asarray(optima)


def gradient(A,X,menus,pweights,group,k,read):
    """Select a single next reference given only the earlier purchased differences."""
    chosen=[];y=[];reward=[]
    for _ in range(k):
        avail=np.flatnonzero(~np.isin(group,group[chosen]))
        if chosen:
            J=np.ix_(chosen,chosen)
            factor=np.linalg.solve(A[J],A[np.ix_(chosen,avail)])
            c=X[:,avail]-X[:,chosen]@factor
            v=A[avail,avail]-np.sum(A[np.ix_(chosen,avail)]*factor,axis=0)
            mu=X[:,chosen]@np.linalg.solve(A[J],y)
        else:
            c=X[:,avail];v=A[avail,avail];mu=np.zeros(len(X))
        assert np.min(v)>0.
        b=c/np.sqrt(v)
        values=np.array([sum(w*gaussian_value(mu[m],b[m,i]) for m,w in zip(menus,pweights))
                         for i in range(len(avail))])
        # A zero means no representable gain, including underflow. First wins ties.
        i=np.argmax(values)
        chosen.append(int(avail[i]))
        reward.append(values[i])
        y.append(float(read(chosen[-1])))
    return np.asarray(chosen),np.asarray(reward),np.asarray(y)


def setup(K,pairs,menus,weights):
    """Construct the common statistical problem without numerical outcomes."""
    left,right=pairs.T
    col=K[:,left]-K[:,right]
    A=col[left]-col[right]+RIDGE*np.eye(len(left))
    assert np.linalg.eigvalsh(A)[0]>0.
    rows=[];w=[]
    for m,h in zip(menus,weights):
        i,j=np.triu_indices(len(m),1)
        rows.extend(zip(m[i],m[j]))
        w.extend([h/len(i)]*len(i))
    i,j=np.asarray(rows).T
    D=col[i]-col[j]
    v=K[i,i]+K[j,j]-2*K[i,j]
    assert abs(sum(w)-1.)<1.e-12
    return A,col,D,v,np.asarray(w)


def verify_gradient(K,pairs,menus,weights,group,order,rewards,dy):
    """Independent Kalman rank-one updates, checking *all* purchased decisions."""
    R=np.eye(len(K))[pairs[:,0]]-np.eye(len(K))[pairs[:,1]]
    mean=np.zeros(len(K))
    V=K.copy()
    err=0.
    for t,n in enumerate(order):
        avail=np.flatnonzero(~np.isin(group,group[order[:t]]))
        cross=V@R[avail].T
        scale=np.sqrt(np.sum(cross.T*R[avail],axis=1)+RIDGE)
        z=cross/scale
        h=np.array([sum(w*gaussian_value(mean[m],z[m,i]) for m,w in zip(menus,weights))
                    for i in range(len(avail))])
        assert n in avail
        j=np.flatnonzero(avail==n).item()
        err=max(err,abs(h[j]-rewards[t]),h.max()-h[j])
        mean+=(dy[t]-R[n]@mean)*z[:,j]/scale[j]
        V-=np.outer(z[:,j],z[:,j])
    assert err<1.e-10,err
    return err


def test_geometry():
    """Quadrature and small exhaustive searches, with no molecular input."""
    rng=np.random.default_rng(20261214142)
    qerr=0.;gap=0.;nquad=0
    for count in [2,3,4,5,8]:
        for trial in range(12):
            a=rng.normal(size=count);b=rng.normal(size=count)
            if trial%4==0:b[1]=b[0]
            if trial%3==0:a.fill(0.)
            if trial==11:b.fill(1.)
            points=[]
            for x,y in combinations(range(count),2):
                if b[x]!=b[y]:
                    v=(a[x]-a[y])/(b[y]-b[x])
                    if abs(v)<12.:points.append(v)
            def integrand(z):
                return (max(a+b*z)-max(a))*np.exp(-.5*z*z)/ROOT2PI
            truth=quad(integrand,-12.,12.,points=points,epsabs=1.e-12,epsrel=1.e-12,limit=100)[0]
            qerr=max(qerr,abs(truth-gaussian_value(a,b)))
            nquad+=1
    for trial in range(6):
        H=rng.normal(size=(18,10))
        K=H@H.T
        p=np.arange(12).reshape(6,2)
        menus=[np.array([12,13]),np.arange(14,18)]
        weights=[.4,.6]
        A,col,D,v,w=setup(K,p,menus,weights)
        bb=np.array([0,1,1,2,3,3])
        k=1+trial%4
        paths,_,values=optimize(A,D,v,w,bb,k)
        def total(seq):
            ans=np.zeros(3)
            for m in range(1,k+1):
                j=list(seq[:m])
                s=np.linalg.inv(A[np.ix_(j,j)])
                proj=np.diag(D[:,j]@s@D[:,j].T)
                ans+=np.array([-max(v-proj),-(v-proj)@w,np.sqrt(proj)@w/ROOT2PI])
            return ans
        trials=[total(seq) for seq in permutations(range(6),k) if len(set(bb[list(seq)]))==k]
        gap=max(gap,abs(np.max(trials,axis=0)-values).max(),
                max(abs(total(paths[p])[i]-values[i]) for i,p in enumerate(STATIC)))
    assert qerr<1.e-10 and gap<1.e-9
    return dict(quadrature_checks=nquad,quadrature_max_abs=float(qerr),
                exhaustive_objectives=18,exhaustive_max_abs=float(gap))


def menu_weights(q,menus):
    """Equal weight to teams, sources within team, backbones within source, then menus."""
    result=[]
    for m in menus:
        i=q.loc[m[0]]
        team=q[q.cluster==i.cluster]
        source=team[team.source==i.source]
        bb=source[source.backbone==i.backbone]
        result.append(1./(q.cluster.nunique()*team.source.nunique()*source.backbone.nunique()*bb.group_id.nunique()))
    return np.asarray(result)


def influence(team,budgets):
    """Descriptive external comparisons. Deletions change scoring weights only."""
    def differences(frame,key):
        x=frame[frame.experiment=='external'].pivot(index=key,columns='policy',values='regret')
        assert len(x)==8 and x.notna().all().all()
        return x.drop(columns='leading').sub(x.leading,axis=0)
    d=differences(team,'cluster')
    b=differences(budgets,'cost')
    assert np.allclose(d.mean(),b.mean(),atol=1.e-12,rtol=0.)
    one=pd.DataFrame([d.drop(index=i).mean() for i in d.index])
    two=pd.DataFrame([d.drop(index=list(i)).mean() for i in combinations(d.index,2)])
    tol=1.e-10
    return pd.DataFrame(dict(gap=d.mean(),team_wins=(d>tol).sum(),
        team_ties=(d.abs()<=tol).sum(),team_losses=(d < -tol).sum(),
        budget_wins=(b>tol).sum(),budget_ties=(b.abs()<=tol).sum(),
        budget_losses=(b < -tol).sum(),leave_one_wins=(one>tol).sum(),
        leave_one_worst_gap=one.min(),leave_two_wins=(two>tol).sum(),
        leave_two_worst_gap=two.min(),
        drop_sherbrooke_thorpe_gap=d.drop(index=['Sherbrooke','2024_Thorpe']).mean())).reset_index()


def evaluate(f,K,y,out):
    import frontier_external as F
    from panel_allocation import decode
    from normalized_decision import probabilities,summarize
    L,S=F.L,F.S
    out.mkdir(parents=True,exist_ok=True)
    audit=test_geometry()
    rows=[];orders=[];geo=[]
    index=dict(zip(f.pair_id,f.index))
    maxerr=0.;graderr=0.;directerr=0.
    for arm,end,ref,q,stored in F.instances(f):
        assert set(ref.cluster).isdisjoint(q.cluster)
        assert not any(L.separation(ref,q).values())
        held=q.cluster.iloc[0] if q.cluster.nunique()==1 else 'all'
        pairs=np.stack([m for m in L.menus(ref) if len(m)==2])
        group=f.backbone.values[pairs[:,0]]
        assert np.all(group==f.backbone.values[pairs[:,1]])
        assert np.all(f.source.values[pairs[:,0]]==f.source.values[pairs[:,1]])
        menus=L.menus(q)
        weights=menu_weights(q,menus)
        A,X,D,v,w=setup(K,pairs,menus,weights)
        plans,visits,optimum=optimize(A,D,v,w,group,8)
        # Query scores and unselected pair differences are absent from the acquisition API.
        ids=np.concatenate(menus)
        local=np.split(np.arange(len(ids)),np.cumsum([len(m) for m in menus])[:-1])
        log=[]
        def acquire(i):
            assert 0<=i<len(pairs) and group[i] not in group[log] and len(log)<8
            log.append(i)
            a,b=pairs[i]
            return y[a]-y[b]
        ag,kg,obs=gradient(A,X[ids],local,weights,group,8,acquire)
        assert len(log)==8 and np.array_equal(log,ag)
        graderr=max(graderr,verify_gradient(K,pairs,menus,weights,group,ag,kg,obs))
        plans['KG']=ag
        lookup={tuple(m):i for i,m in enumerate(pairs)}
        for name in F.POLICIES:
            p=stored[stored.policy==name]
            plans[name]=np.array([lookup[index[t.left],index[t.right]] for t in p.itertuples()])
        for name,indices in plans.items():
            o=pairs[indices]
            assert o.shape==(8,2) and len(set(group[indices]))==8
            assert set(o.ravel())<=set(ref.index) and set(o.ravel()).isdisjoint(ids)
            delta=y[o[:,0]]-y[o[:,1]]
            if name=='KG':np.testing.assert_array_equal(obs,delta)
            # Compare independent direct ridge solves and the archived triangular decoder.
            idx,start,prob,_=probabilities(K,o,delta,menus)
            assert np.array_equal(ids,idx)
            rv,hit=summarize(y[idx],start,{'hard':prob['hard']})['hard']
            value=np.zeros(3)
            for k,(a,b) in enumerate(o,1):
                j=indices[:k]
                orders.append((arm,end,held,name,2*k,f.pair_id[a],f.pair_id[b],
                               kg[k-1] if name=='KG' else None))
                sol=decode(K,o[:k],delta[:k],ids)
                for i,m in enumerate(menus):
                    g=f.loc[m[0]]
                    rows.append((arm,end,name,2*k,*[g[u] for u in S.U],rv[i,k-1],hit[i,k-1]))
                    ix=local[i]
                    win=abs(sol[ix]-sol[ix].max())<=1.e-7
                    target=y[m]
                    loss=target.max()-target[win].mean()
                    acc=np.mean(target.max()-target[win]<=1.e-7)
                    directerr=max(directerr,abs(loss-rv[i,k-1]),abs(acc-hit[i,k-1]))
                cov=D[:,j]@np.linalg.solve(A[np.ix_(j,j)],D[:,j].T)
                residual=v-np.diag(cov)
                value+=np.array([-max(residual),-w@residual,w@np.sqrt(np.maximum(0.,np.diag(cov)))/ROOT2PI])
            if name in STATIC:maxerr=max(maxerr,abs(value[STATIC.index(name)]-optimum[STATIC.index(name)]))
            assert np.all(value<=optimum+1.e-10)
            geo.append((arm,end,held,name,visits,-value[0]/8,-value[1]/8,value[2]/8))
        print('Instance',arm,end,held,visits,flush=True)
    assert maxerr<1.e-10 and directerr<1.e-10
    data=pd.DataFrame(rows,columns=[*KEY,'cost',*S.U,*S.METRIC])
    team=S.reduce(data,c=KEY)
    budgets=S.reduce(data,c=KEY+['cost']).groupby(KEY+['cost'],as_index=False)[S.METRIC].mean()
    mean=team.groupby(KEY,as_index=False)[S.METRIC].mean()
    ledger=pd.DataFrame(orders,columns=['experiment','cutoff','held','policy','cost','left','right','kg'])
    obj=pd.DataFrame(geo,columns=['experiment','cutoff','held','policy','subsets','max_variance','mean_variance','pair_gain'])
    assert not data.duplicated(KEY+['cost']+S.U).any()
    assert len(ledger)==14*9*8 and len(mean)==6*9 and len(budgets)==6*9*8
    # The historical files independently include both score and hit at every budget.
    old=pd.read_csv(F.ROOT/'transfer/budgets.csv',dtype={'cutoff':str}).query("rule=='hard' and view=='fingerprint'")
    cmp=old.merge(budgets,on=KEY+['cost'],validate='1:1')
    assert len(cmp)==144
    err=max((cmp[m+'_x']-cmp[m+'_y']).abs().max() for m in S.METRIC)
    assert err<1.e-11
    orig=pd.read_csv(F.DIR/'reviewed/budgets.csv').query("arm=='external'")
    old=orig[orig.policy.isin(F.POLICIES)].merge(budgets[budgets.experiment=='external'],
        on=['policy','cost'],validate='1:1')
    assert len(old)==24
    err2=max((old[m+'_x']-old[m+'_y']).abs().max() for m in S.METRIC)
    assert err2<1.e-11
    unique=obj[obj.policy=='KG']
    total=int(unique[unique.experiment=='external'].subsets.sum())
    assert len(unique)==14 and total==323299
    audit.update(original_external_budgets=len(old),original_external_max_abs=float(err2),
        all_baseline_budgets=len(cmp),all_baseline_max_abs=float(err),objective_max_abs=float(maxerr),
        ridge_direct_max_abs=float(directerr),kg_rank1_max_abs=float(graderr),instances=len(unique),
        external_feasible_subsets=total,jobs_feasible_subsets=int(unique.subsets.sum()),
        purchases_per_policy=int(len(ledger)//9),menu_prefixes=len(data),ridge=RIDGE)
    print(mean.pivot(index=['experiment','cutoff'],columns='policy',values='regret').round(7).to_string())
    print(audit)
    # Compact full scores by team and budget, retaining every order and design criterion.
    for name,t in [('teams',team),('estimates',mean),('budgets',budgets),('orders',ledger),
                   ('criteria',obj),('influence',influence(team,budgets))]:
        t.to_csv(out/(name+'.csv'),index=False,float_format='%.13g')
    (out/'checks.json').write_text(json.dumps(audit,indent=2)+'\n')


def run(out):
    from check_calendar import inputs
    import frontier_external as F
    f,y=F.outside()
    K=F.L.base.design_matrix(f)
    inv,other,observed=inputs()
    ids=[list(inv).index(x) for x in f.pair_id]
    np.testing.assert_allclose(K,other[np.ix_(ids,ids)],rtol=0.,atol=1.e-12)
    np.testing.assert_allclose(y,observed[0,ids],rtol=0.,atol=1.e-12)
    evaluate(f,K,y,out)


if __name__=='__main__':
    from rdkit import rdBase
    ap=ArgumentParser()
    ap.add_argument('--out',required=True,type=Path)
    args=ap.parse_args()
    if not __debug__:raise RuntimeError('Enable assertions')
    with rdBase.BlockLogs(),threadpool_limits(1):
        run(args.out)
