"""Exploratory no-training challenges. No fitted model or singletons used for these purchases."""
from pathlib import Path
import argparse,json
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from macro_plans import optimize,DEST,digest,ROOT
from formula_decision import kernel
from macro_score import table,check,UNIT
from macro_dependence import resample,describe
from decimal import Decimal
from itertools import combinations

def make(q,groups,ks):
    # Entire menu, ranked by mean dissimilarity or total dissimilarity proxy.
    # For a flat prior the contribution of a pair is proportional to 1/m.
    rows=[];mix=[]
    for g in groups:
        best={}
        for k in range(2,len(g)+1):
            info=[]
            for ii in combinations(range(len(g)),k):
                ds=np.array([np.sqrt(max(0.,1-ks[g[i],g[j]])) for i,j in combinations(ii,2)])
                proxy=ds.mean()*k/len(g)
                info.append((round(proxy*10**10),ii))
            best[k]=max(info,key=lambda x:x[0])
        whole={0:(0,()),len(g):best[len(g)]}
        pair={0:(0,()),2:best[2]}
        mix.append(dict(whole=whole,pair=pair))
    for k in ('whole','pair'):
        for cap,idx,w in optimize(mix,groups,k):
            if cap not in (172,173):continue
            choices=np.zeros(len(q),bool);choices[idx]=True
            rows.append((k,cap,choices))
    return rows

def main(args):
    q=pd.read_csv(args.inputs/'metadata.csv')
    assert digest(args.inputs/'metadata.csv')==json.loads((DEST/'inventory.json').read_text())['metadata']
    prior,plans,_=check(args.csv)
    assert q.pair_id.equals(prior.pair_id)
    groups=[g.index.to_numpy() for _,g in q.groupby('group_id',sort=False)]
    p=1/q.groupby('group_id').pair_id.transform('size').values
    K=kernel(q.variant_smiles)
    flat=make(q,groups,K)
    baseline=('flat',0,np.zeros(len(q),bool))
    selected=[baseline]+flat
    for t in plans[plans.cap.isin([172,173])&(plans.method=='integrated')&(plans.fit=='historical')].itertuples():
        selected.append(('reuse_integrated',t.cap,q.pair_id.isin(t.bought.split()).values))
    y=np.array([int(Decimal(v)*UNIT) for v in pd.read_csv(args.csv,dtype=str).logPeff])[q.pair_id.str[1:].astype(int).values-1]
    masks=np.stack([m for k,c,m in selected])
    a=table(groups,p,y,masks,0)
    h=table(groups,prior.historical_p.values,y,masks,0)
    f=describe(q.variant_smiles)
    sampler=resample(pd.factorize(q.group_id)[0],f['typed'])
    stats=[]
    for j,(k,c,m) in enumerate(selected):
        target=next(u for u,(kk,cc,_) in enumerate(selected) if kk=='reuse_integrated' and cc==(c or 173))
        z=sampler(a[j,:,0]-h[target,:,0])
        stats.append(dict(rule=k,cap=c,spend=int(m.sum()),regret=a[j,:,0].mean(),hit=a[j,:,1].mean(),
            historical_integrated=h[target,:,0].mean(),**z))
    args.out.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(stats).to_csv(args.out/'flat.csv',index=False,float_format='%.12g')
    pd.DataFrame([dict(rule=k,cap=c,ids=' '.join(q.pair_id[m])) for k,c,m in selected]).to_csv(args.out/'flat_ids.csv',index=False)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--inputs',type=Path,required=True)
    a.add_argument('--out',type=Path,required=True)
    a.add_argument('--csv',type=Path,default=ROOT/'cache/jm1c02090_si_001.csv')
    with threadpool_limits(1):main(a.parse_args())
