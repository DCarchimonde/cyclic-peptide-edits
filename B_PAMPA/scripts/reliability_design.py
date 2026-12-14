"""B114. Historical orientation stability as a prior over calibration references."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from sklearn.feature_extraction import DictVectorizer
from sklearn.preprocessing import normalize

import choice_value as cv
import entity_audit
import query_design as query
import ring_context as ring
import source_swap
import support_design as base

PRIMARY='reliability'
SEED=20261214114
PLAN=dict(question='Can a historical directional preference improve acquisition under the original quantitative decoder?',
    history='Opposite study only. Score each prospective binary reference by the fractions of absolute historical gaps explained by each orientation. Divide parent weight uniformly among its contrasts. Remove one historical protocol at a time.',
    reliability='For each orientation take the minimum gain over omitted protocols and both original and mixed kernels, then choose the better orientation or zero.',
    objective='Regularized log volume of the original contrast kernel plus the sum of log(1+reliability) per prefix. Greedy construction and one forward coordinate exchange.',
    controls=['greedy only','original kernel only','quarter bonus','double log bonus','historical backbone sign shuffle','reliability alone'],
    seed=SEED, ridge=base.RIDGE, orientation_tol=1e-10)


def historical_rows(task):
    """Guard against shared compounds across studies without reading target labels."""
    source=task.other
    cache={}
    ta,tb=entity_audit.keys(task.frame,cache)
    sa,sb=entity_audit.keys(source.frame,cache)
    shared=set(ta)|set(tb)
    starts=source.menus.left.to_numpy()
    overlap=np.isin(sa,list(shared)) | np.isin(sb,list(shared))
    clean=~np.logical_or.reduceat(overlap,starts)
    clean &= ~source.menus.backbone_id.isin(task.menus.backbone_id).to_numpy()
    for key in ('parent_id','variant_id'):
        if key in task.frame and key in source.frame:
            ids=set(task.frame.parent_id.astype(str))|set(task.frame.variant_id.astype(str))
            clean &= ~np.logical_or.reduceat(source.frame[key].astype(str).isin(ids).to_numpy(),starts)
    if clean.sum()<2 or source.menus.loc[clean,'protocol_id'].nunique()<3:
        raise ValueError('Insufficient disjoint history')
    return clean


def cross_views(task):
    """Opposite-study by target option similarities without outcome features."""
    data=pd.concat([task.other.frame[source_swap.STRUCTURE],task.frame[source_swap.STRUCTURE]],ignore_index=True)
    mid=len(task.other.frame)
    full=base.design_matrix(data)
    if not np.allclose(task.gram,full[mid:,mid:],atol=1e-10,rtol=0):
        raise ValueError('Changed original kernel')
    states=[tuple(u[0] for u in ring.context(Chem.MolFromSmiles(r.parent_smiles),int(r.parent_n_idx)))
            for r in data.itertuples()]
    vec=DictVectorizer()
    x=vec.fit_transform([{str((i,n,t[i:i+n])):1. for n in (1,2) for i in range(8-n)}
                         for t in states+[t[::-1] for t in states]])
    code=normalize(x[:len(states)]+x[len(states):])
    mix=.5*(full[:mid,mid:]+(code[:mid]@code[mid:].T).toarray())
    if not np.allclose(task.mix,.5*(task.gram+(code[mid:]@code[mid:].T).toarray()),rtol=0,atol=1e-10):
        raise ValueError('Changed ring-state mixture')
    return full[:mid,mid:].copy(),mix


def reliability(votes, gaps, protocol):
    """Lower bound across predeclared donor deletions for either orientation."""
    amounts=np.bincount(protocol,weights=np.abs(gaps))
    scale=amounts.sum()-amounts
    if (scale<=0).any():
        raise ValueError('Degenerate history')
    worst=[]
    for vote in votes:
        totals=np.zeros((len(amounts),vote.shape[1]))
        np.add.at(totals,protocol,gaps[:,None]*vote)
        worst.append((totals.sum(axis=0)-totals)/scale[:,None])
    worst=np.concatenate(worst,axis=0)
    score=np.maximum(np.maximum(worst.min(0),-worst.max(0)),0.)
    if np.any(score>1.+1e-10) or not np.isfinite(score).all():
        raise ArithmeticError('Invalid historical fraction')
    return score


def estimate(task, binary):
    good=historical_rows(task)
    history=task.other.menus
    u,v,weight=query.query_contrasts(history,good)
    owner=np.repeat(np.arange(len(history)),history['size'].to_numpy())[u]
    protocol=pd.factorize(history.protocol_id.to_numpy()[owner],sort=True)[0]
    backbone=pd.factorize(history.backbone_id.to_numpy()[owner],sort=True)[0]
    y=np.asarray(task.other.y)
    gaps=(y[u]-y[v])*weight
    starts=task.menus.left.to_numpy()[binary]
    votes=[]
    for g in cross_views(task):
        c=query.contrast_kernel(g,u,v,starts,starts+1)
        votes.append(np.where(np.abs(c)<=PLAN['orientation_tol'],0.,np.sign(c)))
    score=reliability(votes,gaps,protocol)
    alt=reliability([-v for v in votes],gaps,protocol)
    if not np.array_equal(score,alt):
        raise ArithmeticError('Reference orientation changed reliability')
    flip=np.random.default_rng([SEED,task.idx]).choice([-1.,1.],size=backbone.max()+1)
    placebo=reliability(votes,gaps*flip[backbone],protocol)
    single=reliability(votes[:1],gaps,protocol)
    print(f'{task.name}: disjoint donor parents {good.sum()}, historical edges {len(u)}, positive scores {np.count_nonzero(score)}/{len(score)}, max {score.max():.5f}',flush=True)
    return score,single,placebo


def acquire(cov, bb, weights):
    """Greedy conditional variance and exchange on a diagonally rescaled covariance."""
    diag=np.diag(cov).copy()
    keep=np.ones(len(bb),bool)
    selected=[]
    updates=[]
    for _ in range(8):
        j=int(np.argmax(np.where(keep,diag*weights,-np.inf)))
        if not keep[j] or diag[j]<=0:
            raise ArithmeticError('Invalid covariance or donor selection')
        keep[bb==bb[j]]=False
        selected.append(j)
        col=cov[:,j].copy()
        for u,d in updates:
            col-=u*u[j]/d
        if abs(col[j]-diag[j])>1.e-10:
            raise ArithmeticError('Inconsistent conditional variance')
        updates.append((col,diag[j]))
        diag-=col**2/diag[j]
    greedy=np.asarray(selected)
    root=np.sqrt(weights)
    scaled=(cov*root[:,None])*root[None,:]
    view=cv.World(scaled,np.empty((0,len(bb))),0.)
    exchange,_=cv.exchange((view,),np.empty(0),bb,greedy,volume=True)
    for n in range(1,9):
        i=exchange[:n]
        z=np.linalg.slogdet(scaled[np.ix_(i,i)])[1]
        expected=np.linalg.slogdet(cov[np.ix_(i,i)])[1]+np.log(weights[i]).sum()
        if abs(z-expected)>1e-10:
            raise ArithmeticError('Weighted log volume check failed')
    return greedy,exchange


MAGNITUDE='magnitude'
MAG_PLAN=dict(question='Does unsigned gap size transfer across studies?',
    history='After B114a. Opposite-study data only, all disjoint parents, uniform mass over unordered pairs within each donor parent.',
    magnitude='Local mean of absolute historical gap divided by global mean. Square the mixed-kernel contrast cosine for local weights. Add one global mean pseudo-observation.',
    objective='Original regularized log volume plus the sum of twice the log magnitude per prefix. Greedy and one forward coordinate exchange.',
    controls=['greedy only','original kernel only','direction-averaged state kernel only','single log bonus','permuted donor gaps','magnitude alone'],
    ridge=base.RIDGE,seed=SEED,zero_variance=1e-10)


def local_average(x,weight,y):
    """Predict an unsigned scale relative to the donor's mean absolute gap."""
    mu=weight @ y / weight.sum()
    if mu<=0:
        raise ValueError('No variation in donor')
    ratio=(1.+(weight*y/mu)@x)/(1.+weight@x)
    if not np.isfinite(ratio).all() or np.any(ratio<=0):
        raise ArithmeticError('Nonpositive local scale')
    return ratio


def magnitude(task,binary):
    mask=historical_rows(task)
    u,v,weight=query.query_contrasts(task.other.menus,mask)
    weight*=mask.sum()
    y=np.abs(task.other.y[u]-task.other.y[v])
    a=task.menus.left.to_numpy()[binary]
    f,m=cross_views(task)
    def square_cosine(g,k,h):
        x=query.contrast_kernel(g,u,v,a,a+1)
        den1=k[u,u]+k[v,v]-2*k[u,v]
        den2=h[a,a]+h[a+1,a+1]-2*h[a,a+1]
        ok=np.outer(den1>MAG_PLAN['zero_variance'],den2>MAG_PLAN['zero_variance'])
        z=np.divide(x*x,np.outer(den1,den2),out=np.zeros_like(x),where=ok)
        if z.max()>1+1.e-8 or not np.isfinite(z).all():
            raise ArithmeticError('Invalid squared cosine')
        return np.clip(z,0.,1.)
    z=square_cosine(m,task.other.mix,task.mix)
    score=local_average(z,weight,y)
    if not np.allclose(score,local_average(z,weight,y*17.),rtol=0,atol=1.e-12):
        raise ArithmeticError('Magnitude depends on units')
    shuffled=local_average(z,weight,np.random.default_rng([SEED,task.idx]).permutation(y))
    original=local_average(square_cosine(f,task.other.gram,task.gram),weight,y)
    ring_only=local_average(square_cosine(2*m-f,2*task.other.mix-task.other.gram,2*task.mix-task.gram),weight,y)
    print(f'{task.name}: local magnitude ratio {score.min():.5f} to {score.max():.5f}',flush=True)
    return score,original,ring_only,shuffled


def build(task):
    return schedules(task,PRIMARY)


def build_magnitude(task):
    return schedules(task,MAGNITUDE)


def schedules(task,primary):
    binary=np.flatnonzero(task.menus['size'].eq(2).to_numpy())
    loc=np.full(len(task.menus),-1)
    loc[binary]=np.arange(len(binary))
    if primary==PRIMARY:
        score,original,permuted=estimate(task,binary)
        weights={PRIMARY:1.+score,'donor_original':1.+original,'quarter':1.+.25*score,
                 'double_log':(1.+score)**2,'flipped':1.+permuted}
    elif primary==MAGNITUDE:
        score,original,ring_only,permuted=magnitude(task,binary)
        weights={MAGNITUDE:score**2,'donor_original':original**2,'donor_state':ring_only**2,
                 'single_log':score,'permuted':permuted**2}
    else:
        raise ValueError('Unknown phase')
    a=task.menus.left.to_numpy()[binary]
    h=task.gram[:,a]-task.gram[:,a+1]
    cov=h[a]-h[a+1]+np.eye(len(a))*base.RIDGE
    out={k:[] for k in (*weights,primary+'_greedy',primary+'_only')}
    ids=pd.factorize(task.menus.backbone_id,sort=True)[0]
    for _,_,pool in task.layouts:
        ind=loc[pool]
        if np.any(ind<0):
            raise ValueError('Nonbinary reference')
        block=cov[np.ix_(ind,ind)]
        for k,w in weights.items():
            g,e=acquire(block,ids[pool],w[ind])
            out[k].append(pool[e])
            if k==primary:
                out[primary+'_greedy'].append(pool[g])
        ordered=pool[np.argsort(-score[ind],kind='stable')]
        first=np.unique(ids[ordered],return_index=True)[1]
        out[primary+'_only'].append(ordered[np.sort(first)[:8]])
    return {k:np.stack(rows) for k,rows in out.items()}


SECOND='second_exchange'
SECOND_PLAN=dict(question='Does preserving variation in gap forecasts between donor protocols help acquisition?',
    history='Exploratory B114c after the direction and magnitude experiments. Opposite study only.',
    fitting='One kernel ridge regression with ridge 0.25 on all contrasts for each historical protocol, uniform per-parent mass. Standardize gaps by donor RMS before fitting.',
    objective='Original regularized log determinant augmented with an equally weighted second moment of predicted historical contrasts rescaled by mean original donor contrast variance.',
    controls=['greedy only','centered protocol covariance','original kernel only','state kernel only','historical backbone sign shuffle'],
    ridge=base.RIDGE,seed=SEED)


def predictions(task,binary,good,cross):
    """Columns of the returned matrix are fits using one historical protocol each."""
    source=task.other
    hist=source.menus
    u,v,w=query.query_contrasts(hist,good)
    w*=good.sum()
    owner=np.repeat(np.arange(len(hist)),hist['size'].to_numpy())[u]
    protocol=pd.factorize(hist.protocol_id.to_numpy()[owner],sort=True)[0]
    backbone=pd.factorize(hist.backbone_id.to_numpy()[owner],sort=True)[0]
    gap=source.y[u]-source.y[v]
    gap=gap/np.sqrt(w@(gap*gap)/w.sum())
    flip=np.random.default_rng([SEED,task.idx]).choice([-1.,1.],size=backbone.max()+1)
    labels=np.column_stack([gap,gap*flip[backbone]])
    a=task.menus.left.to_numpy()[binary]
    f,m=cross
    bank=dict(original=(source.gram,f),mixed=(source.mix,m),state=(2*source.mix-source.gram,2*m-f))
    variance=source.gram[u,u]+source.gram[v,v]-2*source.gram[u,v]
    scale=w@variance/w.sum()
    effects={}
    for name,(k,x) in bank.items():
        cov=query.contrast_kernel(k,u,v,u,v)
        target=query.contrast_kernel(x,u,v,a,a+1)
        values=[]
        for group in range(protocol.max()+1):
            i=np.flatnonzero(protocol==group)
            r=cov[np.ix_(i,i)]+np.diag(base.RIDGE/w[i])
            weights=np.linalg.solve(r,labels[i])
            values.append(target[i].T@weights)
        profiles=np.stack(values,axis=1)*np.sqrt(scale/len(values))
        if not np.isfinite(profiles).all():
            raise ValueError('Invalid historical predictions')
        effects[name]=profiles[:,:,0]
        if name=='mixed':
            effects['flipped']=profiles[:,:,1]
    return effects


def build_second(task):
    binary=np.flatnonzero(task.menus['size'].eq(2).to_numpy())
    effects=predictions(task,binary,historical_rows(task),cross_views(task))
    return second_orders(task,binary,effects)


def second_orders(task,binary,effects):
    loc=np.full(len(task.menus),-1)
    loc[binary]=np.arange(len(binary))
    a=task.menus.left.to_numpy()[binary]
    h=task.gram[:,a]-task.gram[:,a+1]
    cov=h[a]-h[a+1]+np.eye(len(a))*base.RIDGE
    bb=pd.factorize(task.menus.backbone_id,sort=True)[0]
    methods={'second':effects['mixed'],'centered':effects['mixed']-effects['mixed'].mean(axis=1,keepdims=True),
             'original':effects['original'],'state':effects['state'],'flipped':effects['flipped']}
    out={}
    for key,forecast in methods.items():
        moment=forecast@forecast.T
        if key=='second':
            reversal=forecast.copy()
            reversal[:,::2]*=-1
            np.testing.assert_allclose(moment,reversal@reversal.T,rtol=0.,atol=1.e-12)
            print(f'{task.name}: mean adjustment {moment.diagonal().mean():.5f}, maximum {moment.diagonal().max():.5f}',flush=True)
        full=cov+moment
        g,e=[],[]
        for _,_,pool in task.layouts:
            ix=loc[pool]
            if np.any(ix<0):
                raise ValueError('Nonbinary candidate')
            greedy,exchange=acquire(full[np.ix_(ix,ix)],bb[pool],np.ones(len(pool)))
            g.append(pool[greedy])
            e.append(pool[exchange])
        out[key+'_greedy']=np.stack(g)
        out[key+'_exchange']=np.stack(e)
    return out


GATE='angular_exchange'
GATE_PLAN=dict(question='Can a continuous measure of NH alignment combine two complementary development selectors?',
    history='B114d. Exploratory after B114a-c, B115 positive spectral exchange and B117 binary. See RELIABILITY_DESIGN.md for protocol.',
    weight='Positive part of cosine of sum of angles of misalignment. Squared cosines measure alignment of target NH and state contrast Gram matrices and retention of projected historical gaps in the NH space.',
    objective='Interpolate between the positive spectral criterion of B115 and additive matched NH contrast of B117. Greedy and forward exchange.',
    controls=['greedy only','target fraction alone','historical fraction alone','geometric mean','linear excess','historical backbone shuffle','spectral endpoint','NH endpoint'],
    ridge=base.RIDGE,seed=SEED,relative_eigenvalue_tol=1.e-8)


def nh_counts(frame):
    records=[]
    for r in frame.itertuples():
        ctx=ring.context(Chem.MolFromSmiles(r.parent_smiles),int(r.parent_n_idx))
        values=np.array([s[0]=='NH' for s in ctx],float)
        records.append(values[:3]+values[:3:-1])
    return np.stack(records)


def weighted_geometry(ds,mask):
    i,j,w=query.query_contrasts(ds.menus,mask)
    features=nh_counts(ds.frame)
    x=(features[i]-features[j])*np.sqrt(w[:,None])
    s=query.contrast_kernel(2*ds.mix-ds.gram,i,j,i,j)*np.sqrt(np.outer(w,w))
    return i,j,w,features,x,s


def projected_energy(s,x,y):
    val,vec=np.linalg.eigh(s)
    basis=vec[:,val>val.max()*GATE_PLAN['relative_eigenvalue_tol']]
    z=basis@(basis.T@y)
    pred=x@np.linalg.lstsq(x,z,rcond=np.sqrt(GATE_PLAN['relative_eigenvalue_tol']))[0]
    return np.divide(np.sum(pred*pred,axis=0),np.sum(z*z,axis=0),
        out=np.zeros(y.shape[1]),where=np.sum(z*z,axis=0)>0).clip(0.,1.)


def angular(t,d):
    return float(max(0.,np.sqrt(t*d)-np.sqrt((1.-t)*(1.-d))))


def alignment(task):
    good=historical_rows(task)
    source=task.other
    i,j,w,_,x,s=weighted_geometry(source,good)
    y=(source.y[i]-source.y[j])*np.sqrt(w)
    code=pd.factorize(source.menus.backbone_id,sort=True)[0]
    bb=np.repeat(code,source.menus['size'].to_numpy())[i]
    signs=np.random.default_rng(SEED).choice([-1.,1.],size=code.max()+1)
    d,null=projected_energy(s,x,np.column_stack([y,y*signs[bb]]))
    _,_,_,features,x,s=weighted_geometry(task,np.ones(len(task.menus),bool))
    h=x@x.T
    t=float(np.clip((h*s).sum()**2/max(1.e-30,(h*h).sum()*(s*s).sum()),0.,1.))
    a=angular(t,d)
    print(f'{task.name}: target {t:.6f}, historical {d:.6f}, flipped {null:.6f}, angular {a:.6f}',flush=True)
    return features,dict(angular=a,target=t,history=d,geometric=np.sqrt(t*d),
                         excess=max(0.,t+d-1.),flipped=angular(t,null),spectral=0.,nh=1.)


def gate_basis(task,features):
    import geometric_design as geo
    m=task.menus
    bb=m.backbone_id.to_numpy()
    start=m.left.to_numpy()
    state=2*task.mix-task.gram
    for _,test,pool in task.layouts:
        u,v,w=query.query_contrasts(m,test)
        r,c,_=geo.geometry(task.gram,start[pool],u,v)
        _,h,_=geo.geometry(state,start[pool],u,v)
        b=(c.T*w)@h
        d,z=np.linalg.eigh((b+b.T)/2)
        pos=(z*np.maximum(0.,d))@z.T
        nh=features[start[pool]]-features[start[pool]+1]
        matched=(nh*nh).sum(axis=1)/np.diag(r)
        yield r,pos,matched,pool,bb[pool]


def interpolated_order(r,pos,matched,bb,a):
    import geometric_design as geo
    if a>=1.-1.e-12:
        order=np.argsort(-np.round(matched,12),kind='stable')
        first=np.unique(bb[order],return_index=True)[1]
        chosen=order[np.sort(first)[:8]]
        return chosen,chosen
    order=np.empty(8,dtype=int)
    available=np.ones(len(bb),bool)
    def value(current,eligible):
        return (1.-a)*geo.advances(r,pos,current,eligible)+a*matched[eligible]
    def objective():
        return sum((1.-a)*geo.score_set(r,pos,order[:n])+a*matched[order[:n]].sum()
                   for n in range(1,len(order)+1))
    total=0.
    for t in range(len(order)):
        eligible=np.flatnonzero(available)
        gains=value(order[:t],eligible)
        k=gains.argmax()
        order[t]=eligible[k]
        total+=(len(order)-t)*gains[k]
        available[bb==bb[order[t]]]=False
    if abs(total-objective())>1.e-9:
        raise ArithmeticError('Greedy objective mismatch')
    greedy=order.copy()
    for t in range(len(order)):
        held=np.delete(order,t)
        eligible=np.flatnonzero(~np.isin(bb,bb[held]))
        gains=sum(value(held[:n],eligible) for n in range(t,len(order)))
        k=gains.argmax()
        old=np.flatnonzero(eligible==order[t]).item()
        if gains[k]>gains[old]+1.e-10:
            order[t]=eligible[k]
            total+=gains[k]-gains[old]
    if abs(total-objective())>1.e-9:
        raise ArithmeticError('Exchange objective mismatch')
    return greedy,order


def build_gate(task):
    features,weights=alignment(task)
    out={}
    for r,pos,matched,pool,bb in gate_basis(task,features):
        orders={a:interpolated_order(r,pos,matched,bb,a) for a in set(weights.values())}
        for name,a in weights.items():
            greedy,exchange=orders[a]
            out.setdefault(name+'_exchange',[]).append(pool[exchange])
            if name=='angular':
                out.setdefault('angular_greedy',[]).append(pool[greedy])
    return {key:np.stack(v) for key,v in out.items()}


LOCAL='leading_exchange'
LOCAL_PLAN=dict(use_donor=False,
    question='Can the leading mode of target ring-state variation replace a labeled historical study?',
    history='Exploratory after B114d. A structural diagnostic examined projected energy in candidate unlabeled spaces before scoring this phase.',
    weight='As B114d, replace the donor projection by the projection of the leading eigenvector of the weighted target state contrast kernel onto the weighted NH contrast column space. Tied leading subspaces use average squared projection. Count distinct neighbors at distance three.',
    objective=GATE_PLAN['objective'],controls=['greedy only','state feature variance','one-sided Gram retention','two-sided Gram retention'],
    ridge=base.RIDGE,seed=SEED,relative_eigenvalue_tol=1.e-8,tie_tolerance=1.e-10,permutations=32)


def local_alignment(task):
    if task.other is not None:
        raise ValueError('This phase takes no historical inputs')
    i,j,w,features,_,s=weighted_geometry(task,np.ones(len(task.menus),bool))
    for n,r in enumerate(task.frame.itertuples()):
        mol=Chem.MolFromSmiles(r.parent_smiles)
        cycle,=[z for z in mol.GetRingInfo().AtomRings() if r.parent_n_idx in z and len(z)>=9]
        size=sum(mol.GetAtomWithIdx(k).GetAtomicNum() in (7,8) for k in cycle)
        if size<6:
            raise ValueError('Three distinct distance shells required')
        if size==6:
            features[n,0]/=2
    x=(features[i]-features[j])*np.sqrt(w[:,None])
    h=x@x.T
    t=float(np.clip((h*s).sum()**2/max(1.e-30,(h*h).sum()*(s*s).sum()),0.,1.))
    val,vec=np.linalg.eigh(s)
    eps=LOCAL_PLAN['relative_eigenvalue_tol']
    modes=vec[:,val>=val.max()*(1.-eps)]
    p=x@np.linalg.pinv(x,rcond=np.sqrt(eps))
    ps=p@s
    retention={'leading':((p@modes)**2).sum()/modes.shape[1] if val.max()>1.e-12 else 0.,
               'variance':np.trace(ps)/max(np.trace(s),1.e-30),
               'one_sided':(ps*ps).sum()/max((s*s).sum(),1.e-30),
               'two_sided':((ps@p)**2).sum()/max((s*s).sum(),1.e-30)}
    coefficients={k:angular(t,float(np.clip(v,0.,1.))) for k,v in retention.items()}
    print(f'{task.name}: target {t:.7f}, leading dimension {modes.shape[1]}, retention {retention["leading"]:.7f}, coefficients {coefficients}',flush=True)
    return features,coefficients


def permuted_orders(r,pos,matched,bb,a,rng,counts):
    import geometric_design as geo
    n=LOCAL_PLAN['permutations']
    tol=LOCAL_PLAN['tie_tolerance']
    priority=np.stack([rng.permutation(len(bb)) for _ in range(n)])
    # Identical prefixes imply identical candidate scores. Memoize both
    # forward choice and replacement ties before applying random priorities.
    cache={}
    result=np.empty((n,8),int)
    for row in range(n):
        order=result[row]
        for t in range(8):
            fixed=order[:t]
            key=tuple(fixed)
            if key not in cache:
                eligible=np.flatnonzero(~np.isin(bb,bb[fixed]))
                gains=(1.-a)*geo.advances(r,pos,fixed,eligible)+a*matched[eligible]
                cache[key]=eligible[gains>=gains.max()-tol]
                counts[0]+=1
                counts[1]+=int(len(cache[key])>1)
            ties=cache[key]
            order[t]=ties[np.argmin(priority[row,ties])]
        for t in range(8):
            key=('replace',t,*order)
            if key not in cache:
                held=np.delete(order,t)
                eligible=np.flatnonzero(~np.isin(bb,bb[held]))
                values=sum((1.-a)*geo.advances(r,pos,held[:n],eligible)+a*matched[eligible]
                           for n in range(t,8))
                old=values[eligible==order[t]].item()
                ties=eligible[(values>=values.max()-tol)&(values>old+tol)]
                cache[key]=ties if len(ties) else order[t:t+1].copy()
                counts[2]+=1
                counts[3]+=int(len(cache[key])>1)
            ties=cache[key]
            order[t]=ties[np.argmin(priority[row,ties])]
    return result


def build_local(task):
    features,weights=local_alignment(task)
    out={}
    rng=np.random.default_rng(SEED)
    counts=np.zeros(4,int)
    changed=0
    for r,pos,matched,pool,bb in gate_basis(task,features):
        orders={a:interpolated_order(r,pos,matched,bb,a) for a in set(weights.values())}
        for key,a in weights.items():
            greedy,exchange=orders[a]
            out.setdefault(key+'_exchange',[]).append(pool[exchange])
            if key=='leading':
                out.setdefault('leading_greedy',[]).append(pool[greedy])
                orders_random=permuted_orders(r,pos,matched,bb,a,rng,counts)
                changed+=np.any(orders_random!=exchange,axis=1).sum()
                for idx,order in enumerate(orders_random):
                    out.setdefault(f'permutation_{idx:02d}',[]).append(pool[order])
    print(f'{task.name}: greedy ties {counts[1]}/{counts[0]} unique decisions, exchange ties {counts[3]}/{counts[2]}, changed orders {changed}/{100*LOCAL_PLAN["permutations"]}',flush=True)
    return {key:np.stack(v) for key,v in out.items()}


def check_history(out):
    """Audit identities in the complete two-study benchmark independently of scheduling."""
    import design_benchmark as bench
    data,_=base.frozen_inputs()
    ids={}
    cache={}
    for name in base.SOURCES:
        frame=data.loc[data.source.eq(name),['parent_id','variant_id','parent_smiles','variant_smiles','backbone_id']]
        if frame.isna().any().any():
            raise ValueError('Missing identity')
        a,b=entity_audit.keys(frame,cache)
        ids[name]=dict(molecule_id=set(frame.parent_id)|set(frame.variant_id),
                       isomeric_graph=set(a)|set(b),backbone=set(frame.backbone_id))
    names=list(ids)
    shared={k:len(ids[names[0]][k]&ids[names[1]][k]) for k in ids[names[0]]}
    record=dict(archive=base.ARCHIVE,identity='Parent or variant at either end. Canonical isomeric SMILES with atom maps removed.',
                unique={n:{k:len(v) for k,v in entries.items()} for n,entries in ids.items()},shared=shared)
    if any(shared.values()):
        raise ValueError('Overlap detected in source panels')
    out.mkdir(parents=True,exist_ok=True)
    bench.save(out/'identity_audit.json',record)
    print(record,flush=True)


if __name__=='__main__':
    import design_benchmark as bench
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--threads',type=int,default=1)
    parser.add_argument('--phase',choices=(PRIMARY,MAGNITUDE,SECOND,GATE,LOCAL,"identity"),default=PRIMARY)
    args=parser.parse_args()
    if args.phase=='identity':
        check_history(args.out)
        raise SystemExit(0)
    plan,builder={PRIMARY:(PLAN,build),MAGNITUDE:(MAG_PLAN,build_magnitude),
                  SECOND:(SECOND_PLAN,build_second),GATE:(GATE_PLAN,build_gate),
                  LOCAL:(LOCAL_PLAN,build_local)}[args.phase]
    bench.run(args.out,plan,builder,args.phase,threads=args.threads,module=Path(__file__))
