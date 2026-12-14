"""Post hoc structure-only challenge conditional on the forecast's incumbent."""
import argparse
from decimal import Decimal
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import DataStructs
from threadpoolctl import threadpool_limits

from macro_dependence import resample, describe, SEED, BOOT
from verify_macro import D, FITS, table, panel_stats, DEFAULT


def order(groups,p,sim,cap):
    # Break all ties by archive order. Buy one incumbent and its farthest
    # challenger in as many groups as affordable, starting at highest distance.
    pairs=[]
    for j,g in enumerate(groups):
        a=next(i for i in g if p[i]>0)
        b=min((i for i in g if i!=a),key=lambda i:sim[a,i])
        pairs.append((sim[a,b],j,a,b))
    taken=set()
    for _,j,a,b in sorted(pairs)[:cap//2]:
        taken.update((a,b))
    # Farthest from the nearest already selected option of the same group.
    while len(taken)<cap:
        extra=[]
        for j,g in enumerate(groups):
            present=taken.intersection(g)
            if present:
                for i in g:
                    if i not in present:
                        extra.append((max(sim[i,k] for k in present),j,i))
        if not extra:break
        taken.add(min(extra)[-1])
    assert len(taken)==cap
    return taken


def run(base,source,inputs,out):
    frozen=base/'results/closure/macro'
    info=json.loads((frozen/'inventory.json').read_text())
    assert hashlib.sha256(source.read_bytes()).hexdigest()==info['source_sha256']
    file=inputs/'metadata.csv'
    assert hashlib.sha256(file.read_bytes().replace(b'\r\n',b'\n')).hexdigest()==info['metadata']
    q=pd.read_csv(file)
    prior=pd.read_csv(frozen/'prior.csv')
    assert prior[['pair_id','group_id']].equals(q[['pair_id','group_id']])
    groups=[g.index.to_list() for _,g in q.groupby('group_id',sort=False)]
    plans=table(frozen/'plans.csv')
    desc=describe(q.variant_smiles)
    sim=np.array([DataStructs.BulkTanimotoSimilarity(b,desc['bits']) for b in desc['bits']])
    caps=(69,172,173,346,519,693)
    panels=[]; selections={}
    for fit in FITS:
        p=prior[fit+'_p'].to_numpy()
        for cap in caps:
            spend=next(int(r['spend']) for r in plans
                       if r['fit']==fit and r['method']=='integrated' and int(r['cap'])==cap)
            taken=order(groups,p,sim,spend)
            selections[fit,cap]=taken
            panels.append(dict(fit=fit,cap=cap,spend=len(taken),
                               bought=' '.join(q.pair_id.iloc[sorted(taken)])))
    out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(panels).to_csv(out/'anchor_panels.csv',index=False,lineterminator='\n')
    # All selections above are post hoc but use only structure and prior support.
    observed=table(source)
    y=[int(D*Decimal(observed[int(i[1:])-1]['logPeff'])) for i in q.pair_id]
    alias=q.pair_id
    raw=table(frozen/'scored/scores.csv')
    archived={(r['fit'],int(r['cap'])):float(r['regret']) for r in raw
              if float(r['radius'])==0 and r['method']=='integrated'}
    block=pd.factorize(q.group_id)[0]
    samplers={s:resample(block,desc[s]) for s in ('typed','generic')}
    draws=np.random.default_rng(SEED).integers(0,len(groups),(BOOT,len(groups)))
    pair_rows=[]; scores=[]
    def compare(fit,cap,left,right,d):
        l,h=np.quantile(d[draws].mean(axis=1),[.025,.975])
        record=dict(fit=fit,cap=cap,left=left,right=right,left_minus_right=d.mean(),
                    menu_q025=l,menu_q975=h,
                    positive=sum(d>1e-12),negative=sum(d< -1e-12),equal=sum(abs(d)<=1e-12))
        for key,sampler in samplers.items():
            estimates=sampler(d)
            for metric in ['q025','q975','omit_one_low','omit_one_high']:
                record[key+'_'+metric]=estimates[metric]
        pair_rows.append(record)

    null=np.array([[sum(max(y[i] for i in g)-y[i] for i in g)/len(g)/D,
                    sum(max(y[i] for i in g)-y[i]<=1 for i in g)/len(g)] for g in groups])
    scores.append(dict(fit='uniform',cap=0,method='prior',spend=0,regret=null[:,0].mean(),
                       hit=null[:,1].mean(),gain=0.,changed=0,full=0))
    for fit in FITS:
        w=[int(2*v) for v in prior[fit+'_p']]
        def evaluate(method,cap,ids):
            metrics=np.array([panel_stats(g,ids,y,w,0) for g in groups])
            loss=metrics[:,0]/(2*D)
            scores.append(dict(fit=fit,cap=cap,method=method,spend=len(ids),regret=loss.mean(),
                hit=metrics[:,1].mean()/2,gain=metrics[:,2].mean()/(2*D),changed=sum(metrics[:,3]),
                full=sum(set(g)<=ids for g in groups)))
            return loss
        no_read=evaluate('prior',0,set())
        compare(fit,0,'uniform_prior','forecast_prior',null[:,0]-no_read)
        for cap in caps:
            b=next(r['bought'].split() for r in plans
                   if r['fit']==fit and r['method']=='integrated' and int(r['cap'])==cap)
            proposal=set(alias.index[alias.isin(b)])
            assert len(proposal)==len(b)==len(selections[fit,cap])<=cap
            ref=evaluate('integrated',cap,proposal)
            assert abs(ref.mean()-archived[fit,cap])<1e-12
            anchor=evaluate('anchor',cap,selections[fit,cap])
            compare(fit,cap,'anchor','integrated',anchor-ref)
    for title,data in [('anchor_scores',scores),('anchor_paired',pair_rows)]:
        pd.DataFrame(data).to_csv(out/(title+'.csv'),index=False,lineterminator='\n',float_format='%.13g')
    print(dict(panels=len(panels),scores=len(scores),comparisons=len(pair_rows),draws=BOOT,seed=SEED))


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions.')
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--base',type=Path,default=DEFAULT)
    a.add_argument('--inputs',type=Path,required=True)
    a.add_argument('--csv',type=Path)
    a.add_argument('--out',type=Path,required=True)
    args=a.parse_args()
    with threadpool_limits(1):
        run(args.base,args.csv or args.base/'cache/jm1c02090_si_001.csv',args.inputs,args.out)
