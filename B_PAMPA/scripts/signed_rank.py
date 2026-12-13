"""B104. Test signed ranks under all subsets of eight high-use donor backbones."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from threadpoolctl import threadpool_limits
import cluster_review as audit
import contrast_precision as prec
import coverage_challenge as split
import decision_compare as review
import heldout_design as study
import reference_stability as stress
import reference_stability_subsets as subsets
import ring_context as ring
import ring_context_controls as controls
import source_swap
import support_design as base

# All orders except control 0 are exchange D-opt. Only the decoder changes.
ARMS = ('original_greedy_raw','original_exchange_raw','undirected_exchange_raw',
        'undirected_exchange_sign','signed_rank','median_clip','pair_normalized')
PRIMARY = ARMS.index('signed_rank')
SUBSETS = subsets.SETS


def transforms(d):
    """Row = one available prefix. Tied absolute gaps share midranks."""
    a = np.round(np.abs(d),12)
    mid = rankdata(a, axis=1, method='average')
    # Remove exact zeros from the rank universe. Zero gaps have zero votes.
    mid -= np.sum(a==0,axis=1,keepdims=True)
    nz = np.maximum(1,(a>0).sum(axis=1,keepdims=True))
    ranks = np.where(a>0,np.sign(d)*mid/nz,0.)
    # Only median_clip has a fallback when the median is exactly zero.
    scale = np.median(a,axis=1,keepdims=True)
    clip = np.clip(d,-np.where(scale>0,scale,np.inf),np.where(scale>0,scale,np.inf))
    ratio = np.hypot(d[:,:,None],d[:,None,:])
    unit = np.divide(d[:,:,None],ratio,out=np.zeros_like(ratio),where=ratio>0).mean(axis=2)
    return np.stack((d,np.sign(d),ranks,clip,unit),axis=-1)


def check():
    z=np.array([[0.,.01,-.01,-.02],[0.,0.,0.,0.],[.1,-.3,.4,.0]])
    a=transforms(z)
    if (not np.allclose(a[0,:,2],[0,.5,-.5,-1.]) or a[1].any() or
        not np.allclose(a[:,:,2],transforms(np.sign(z)*z*z)[:,:,2]) or
        not np.allclose(a,-transforms(-z)) or not np.allclose(a[:,::-1],transforms(z[:,::-1]))):
        raise ValueError('Rank ties, oddness, monotone map or permutation failed')


def score(g,menus,y,view,q,orders,rich):
    unique,inv = np.unique(orders,axis=0,return_inverse=True)
    a=menus.left.to_numpy()[unique]
    d=y[a]-y[a+1]
    if np.intersect1d(q,np.r_[a.ravel(),(a+1).ravel()]).size:
        raise ValueError('Reference in query')
    x=(g[q[:,None,None],a]-g[q[:,None,None],a+1]).swapaxes(0,1)
    l,r=a[:,:,None],a[:,None,:]
    k=(g[l,r]-g[l,r+1])-(g[l+1,r]-g[l+1,r+1])+np.eye(8)*base.RIDGE
    acc=np.zeros((len(view),len(a),5 if rich else 1,3))
    for n in range(1,9):
        rhs=transforms(d[:,:n]) if rich else d[:,:n,None]
        pred=x[:,:,:n]@np.linalg.solve(k[:,:n,:n],rhs)
        loss,hit=base.outcomes(y[q],pred.swapaxes(0,1).reshape(len(q),-1),view)
        acc+=np.stack((loss,hit,loss>=audit.LARGE),axis=-1).reshape(acc.shape)/8
    return acc[:,inv.ravel()]


def evaluate(views,menus,y,layouts,orders):
    # Visits per parent, retained across all 256 scenarios. Each fold is independent of paid labels.
    per=np.zeros((len(menus),len(SUBSETS),len(ARMS),3))
    counts=np.zeros(len(menus),int)
    for j,(_,test,_) in enumerate(layouts):
        view=menus.loc[test].reset_index(drop=True).copy()
        view['left']=view['size'].cumsum()-view['size']
        q=np.flatnonzero(np.repeat(test,menus['size'].to_numpy()))
        pair=orders[j,:,:2].reshape(-1,8)
        control=score(views['original'],menus,y,view,q,pair,False)
        advanced=score(views['undirected'],menus,y,view,q,orders[j,:,1],True)
        per[test,:,:2]+=control.reshape(len(view),len(SUBSETS),2,3)
        per[test,:,2:]+=advanced
        counts[test]+=1
    if not np.all(counts==20) or not np.isfinite(per).all():
        raise ArithmeticError('Missing parent exposure')
    return per/20


def summarize(name,index,menus,per,refs,replay,scores,stats,intervals):
    vals=per.mean(axis=0)
    for n in (0,1,2,4,8):
        k=SUBSETS.index(tuple(range(n)))
        for j,arm in enumerate(ARMS[:4]):
            ref=refs.loc[(name,n,arm)]
            for e,metric in enumerate(review.ENDPOINTS):
                replay.append(dict(target=name,removed=n,policy=arm,endpoint=metric,expected=ref[metric],
                                   current=vals[k,j,e],match=abs(vals[k,j,e]-ref[metric])<1e-10))
    for ix,subset in enumerate(SUBSETS):
        scores.append(dict(target=name,removed='|'.join(str(s+1) for s in subset) or 'none',
            count=len(subset),**dict(zip(ARMS,vals[ix,:,0],strict=True))))
    groups={k:review.weights(menus[k],index,i) for i,k in enumerate(review.CLUSTERS)}
    for ix,arm in enumerate(ARMS):
        if ix==PRIMARY:
            continue
        delta=per[:,:,PRIMARY]-per[:,:,ix]
        est=delta[:,:,0].mean(axis=0)
        for k in [*range(9),None]:
            x=est[[j for j,s in enumerate(SUBSETS) if k is None or len(s)==k]]
            stats.append(dict(target=name,control=arm,count=k,all_subsets=k is None,
                subsets=len(x),lower=int((x < -audit.TOL).sum()),higher=int((x > audit.TOL).sum()),
                minimum=x.min(),mean=x.mean(),maximum=x.max()))
        for scenario,d in [('intact',delta[:,0]),('all_absent',delta[:,-1]),
                           ('equal_patterns',delta.mean(axis=1))]:
            r=dict(target=name,control=arm,scenario=scenario,parents=len(menus),
                **dict(zip(review.ENDPOINTS,d.mean(axis=0),strict=True)))
            for key,(code,count,w) in groups.items():
                totals=np.bincount(code,weights=d[:,0])
                draws=(w@totals)/(w@count)
                prefix=key.split('_')[0]
                r[prefix+'_lo'],r[prefix+'_hi']=np.quantile(draws,[.025,.975])
                r[prefix+'_equal']=(totals/count).mean()
            r['primary']=scenario=='equal_patterns' and ix<2
            r['support']=bool(r['regret'] < -audit.TOL and max(r['protocol_hi'],
                             r['protocol_equal'],r['backbone_equal'])<0)
            intervals.append(r)


def main(out):
    out.mkdir(exist_ok=True,parents=True)
    if any(out.iterdir()) or len(SUBSETS)!=256 or base.RIDGE!=.25:
        raise ValueError('Choose fresh output with B100 subset grid')
    check()
    ref_dir=base.ROOT/'reference_context'
    fn=ref_dir/'means.csv'
    if prec.hash_file(fn)!='3855bd1dbf802e69eb20572d0ebcd003bebeba1525d37e6851816bf1b60ac0a5':
        raise ValueError('Changed B103')
    refs=pd.read_csv(fn).set_index(['target','removed','policy'],verify_integrity=True)
    old=json.loads((base.ROOT/'reference_stability/subsets/plan.json').read_bytes())['hashes']
    split.write(out/'plan.json',dict(primary=ARMS[PRIMARY],arms=ARMS,controls=ARMS[:2],
        question='Does keeping ordinal contrast magnitudes improve the expected loss under variable availability?',
        estimand='Average over all 256 subsets of missing high-use backbones, then compare to both historical KRR designs on the same pools.',
        rule='All four estimates below -1e-7 with negative upper protocol limit and negative equal protocol and backbone differences.',
        sensitivity='Report intact and all-absent separately alongside sign-only, raw and two bounded transforms.',
        selection='Development analysis motivated by B100 and B103. Uniform pattern weights correspond to independent 50% unavailability among these eight only.',
        code_lf=prec.hash_file(Path(__file__)),seed=review.SEED,inputs=base.ARCHIVE,
        prior_orders=old,draws=audit.DRAWS))
    frames,_=base.frozen_inputs()
    inputs,hashes={},{}
    for i,(name,count) in enumerate(base.SOURCES.items()):
        f=frames.loc[frames.source.eq(name)].reset_index(drop=True)
        m=base.groups(f,count)
        x=f[source_swap.STRUCTURE]
        bank,_=ring.views(x)
        views,_,_=controls.designs(x,m,i,bank)
        layouts,orders,_=subsets.freeze(i,name,m,study.identities(f,m),views['original'])
        hashes[name]=stress.digest(orders,layouts)
        if hashes[name]!=old[name]:
            raise ValueError('Changed B100 purchases')
        inputs[name]=i,m,f,layouts,orders,{k:views[k] for k in ('original','undirected')}
    split.write(out/'designs.json',hashes)
    replay,scores,stats,intervals=[],[],[],[]
    for name,(i,m,f,layouts,orders,views) in inputs.items():
        per=evaluate(views,m,f.variant_y.to_numpy(float),layouts,orders)
        summarize(name,i,m,per,refs,replay,scores,stats,intervals)
        print('B104 scored',name,flush=True)
    if len(replay)!=120 or not all(r['match'] for r in replay) or sum(r['primary'] for r in intervals)!=4:
        raise ArithmeticError('Incomplete B103 replay')
    for file,rows in [('patterns',scores),('ranges',stats),('contrasts',intervals),('replay',replay)]:
        pd.DataFrame(rows).to_csv(out/(file+'.csv'),index=False,lineterminator='\n')
    passed=sum(r['support'] for r in intervals if r['primary'])
    split.write(out/'status.json',dict(status='OK',passed=passed,replay=len(replay),
        sha256_lf={p.name:prec.hash_file(p) for p in sorted(out.iterdir())}))
    print(f'B104 replay=120/120 passed={passed}/4')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--threads',type=int,default=1)
    a=p.parse_args()
    if a.threads<1:
        p.error('threads must be positive')
    with threadpool_limits(limits=a.threads):
        main(a.out)
