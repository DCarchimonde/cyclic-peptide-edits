"""B107. Hold purchases fixed and separate kernel effects from label transforms."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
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
import signed_rank as ranks
import source_swap
import support_design as base

KERNELS=('original','undirected')
LABELS=('raw','sign','rank')
SIZE=np.array([len(s) for s in subsets.SETS])
REPLAY=['original_exchange_raw','undirected_exchange_raw','undirected_exchange_sign','signed_rank']
COLS=['target','kernel','label','removed','regret','hit','large_loss']


def evaluate(views,m,y,layouts,orders):
    result=np.zeros((len(m),256,2,3,3))
    for j,(_,test,_) in enumerate(layouts):
        view=m.loc[test].reset_index(drop=True).copy()
        view['left']=view['size'].cumsum()-view['size']
        q=np.flatnonzero(np.repeat(test,m['size'].to_numpy()))
        # B100 exchange purchases only, across the same 256 availability patterns.
        for k,key in enumerate(KERNELS):
            result[test,:,k]+=ranks.score(views[key],m,y,view,q,orders[j,:,1],True)[:,:,:3]
    if not np.isfinite(result).all() or not np.all(np.sum([t for _,t,_ in layouts],axis=0)==20):
        raise ArithmeticError('Invalid layout count or outcomes')
    return result/20


def mix(x,p):
    w=np.array([math.comb(8,k)*p**k*(1-p)**(8-k) for k in range(9)])
    if not np.isclose(w.sum(),1):
        raise ArithmeticError('Invalid weights')
    return np.tensordot(w,x,axes=(0,0))


def summarize(i,name,m,values,source,rows,contrasts,patterns,curves):
    overall=values.mean(axis=0)
    stored=source[source.target==name]
    if stored.removed.tolist()!=['|'.join(str(r+1) for r in s) or 'none' for s in subsets.SETS]:
        raise ValueError('Subset order changed')
    current=np.column_stack((overall[:,0,0,0],overall[:,1,:,0]))
    err=float(np.abs(current-stored[REPLAY].to_numpy()).max())
    if err>1.e-10:
        raise ArithmeticError('B104 replay mismatch')
    grouped=np.stack([values[:,SIZE==j].mean(axis=1) for j in range(9)],axis=1)
    for k,kernel in enumerate(KERNELS):
        for t,label in enumerate(LABELS):
            for j in range(9):
                rows.append([name,kernel,label,j,*grouped[:,j,k,t].mean(axis=0)])
    for j,ids in enumerate(stored.removed):
        patterns.append(dict(target=name,removed=ids,count=SIZE[j],
            **{f'{kernel}_{label}':overall[j,k,t,0] for k,kernel in enumerate(KERNELS)
               for t,label in enumerate(LABELS)}))
    # n parents x 9 outage counts x 3 readouts x 3 endpoints
    diff=grouped[:,:,1]-grouped[:,:,0]
    even=(values[:,:,1]-values[:,:,0]).mean(axis=1)
    if not np.allclose(mix(diff.transpose(1,0,2,3),.5),even,atol=1e-12,rtol=0):
        raise ArithmeticError('Subset mixture error')
    per=np.concatenate([diff,even[:,None]],axis=1)
    est=per.mean(axis=0)
    for c,key in enumerate(review.CLUSTERS):
        code,count,w=review.weights(m[key],i,c)
        totals=np.zeros((len(count),10*3))
        np.add.at(totals,code,per[:,:,:,0].reshape(len(m),-1))
        draws=((w@totals)/(w@count)[:,None]).reshape(audit.DRAWS,10,3)
        equal=(totals/count[:,None]).mean(axis=0).reshape(10,3)
        # Joint radius for the nine count strata x three label rules, within one study.
        # Any convex combination of these strata inherits the radius for its rule.
        radius=np.quantile(np.max(np.abs(draws[:,:9]-est[None,:9,:,0]),axis=(1,2)),.95)
        for j in range(10):
            for t,label in enumerate(LABELS):
                lo,hi=np.quantile(draws[:,j,t],[.025,.975])
                delta=est[j,t,0]
                contrasts.append(dict(target=name,label=label,cluster=key,
                    scenario='uniform_patterns' if j==9 else 'fixed_count',count=None if j==9 else j,
                    delta=delta,lower=lo,upper=hi,sim_lo=delta-radius,sim_hi=delta+radius,
                    equal=equal[j,t],delta_hit=est[j,t,1],delta_large_loss=est[j,t,2]))
        if key=='protocol_id':
            for p in np.linspace(0,1,101):
                d=mix(est[:9],p)
                for t,label in enumerate(LABELS):
                    curves.append(dict(target=name,label=label,p_missing=p,delta=d[t,0],
                                       sim_lo=d[t,0]-radius,sim_hi=d[t,0]+radius))
    return err


def main(out):
    out.mkdir(exist_ok=True,parents=True)
    if any(out.iterdir()) or audit.DRAWS!=5000:
        raise ValueError('Use fresh output and original draws')
    src=base.ROOT/'signed_rank'
    if prec.hash_file(src/'patterns.csv')!=json.loads((src/'status.json').read_bytes())['sha256_lf']['patterns.csv']:
        raise ValueError('Changed B104')
    ref=pd.read_csv(src/'patterns.csv')
    old=json.loads((src/'designs.json').read_bytes())
    split.write(out/'plan.json',dict(
        question='Does the ring-state channel help on identical exchange purchases under each of three observation rules?',
        focal='Quantitative differences in both arms. Evaluate intact, every missing count and the uniform distribution over subsets.',
        motivation='B104 showed little incremental benefit of ranks over measured differences in the same kernel.',
        contrast='Ring-state mixture minus original. Each label rule is held fixed in the contrast.',
        simultaneous='95th percentile of maximum absolute protocol or backbone bootstrap error over 9 counts by 3 label rules within study. The same radius bounds mixtures.',
        primary_scoring='All 8 even budgets, then repeated layouts within each parent, then parents. Reweight fixed sublibrary or backbone results.',
        inputs=base.ARCHIVE,seed=review.SEED,selected_orders=old,
        code={p.name:prec.hash_file(p) for p in (Path(__file__),Path(ranks.__file__))}))
    frames,_=base.frozen_inputs()
    rows,contrasts,patterns,curves,errors=[],[],[],[],[]
    for i,(name,n) in enumerate(base.SOURCES.items()):
        f=frames.loc[frames.source.eq(name)].reset_index(drop=True)
        m=base.groups(f,n)
        x=f[source_swap.STRUCTURE]
        bank,_=ring.views(x)
        views,_,_=controls.designs(x,m,i,bank)
        layouts,orders,_=subsets.freeze(i,name,m,study.identities(f,m),views['original'])
        if stress.digest(orders,layouts)!=old[name]:
            raise ValueError('B104 orders differ')
        values=evaluate(views,m,f.variant_y.to_numpy(float),layouts,orders)
        errors.append(summarize(i,name,m,values,ref,rows,contrasts,patterns,curves))
        print('B107 scored',name,flush=True)
    for file,df in [('strata',pd.DataFrame(rows,columns=COLS)),('contrasts',pd.DataFrame(contrasts)),
                    ('patterns',pd.DataFrame(patterns)),('mixtures',pd.DataFrame(curves))]:
        df.to_csv(out/(file+'.csv'),index=False,lineterminator='\n')
    split.write(out/'status.json',dict(status='OK',replay=len(ref)*len(REPLAY),maximum_error=max(errors),
        sha256_lf={p.name:prec.hash_file(p) for p in sorted(out.iterdir())}))
    print('B107 replay=2048/2048',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--threads',type=int,default=1)
    a=p.parse_args()
    if a.threads<1:
        p.error('threads must be positive')
    with threadpool_limits(limits=a.threads):
        main(a.out)
