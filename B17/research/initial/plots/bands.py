"""Exploratory uniform resampling sensitivities for threshold counts and exact hits."""
from pathlib import Path
import numpy as np, pandas as pd,os
from threadpoolctl import threadpool_limits
root=Path(__file__).resolve().parents[1]/'data/f7'
def summarize(x):
    a=x.regret_A.to_numpy();b=x.regret_B.to_numpy();n=len(x)
    vals=np.unique(np.r_[0,a,b])
    # Paired group by threshold. Only columns with at least one difference can vary.
    z=(a[:,None]<=vals).astype(float)-(b[:,None]<=vals)
    blocks,idx=np.unique(x.block,return_inverse=True)
    y=np.zeros((len(blocks),len(vals)));np.add.at(y,idx,z)
    size=np.bincount(idx)
    w=np.random.default_rng(92817).multinomial(len(blocks),np.full(len(blocks),1/len(blocks)),size=10000)
    draws=(w@y)/(w@size)[:,None]
    hit_lo,hit_hi=np.quantile(draws[:,0],[.025,.975]);D=z.mean(axis=0)
    h=np.quantile(np.max(abs(draws-D),axis=1),.95)
    return dict(n=n,blocks=len(blocks),hitA=sum(a==0),hitB=sum(b==0),hit_difference=D[0],hit_lo=hit_lo,hit_hi=hit_hi,radius=h,
        range_low=D.min(),range_high=D.max(),avgA=a.mean(),avgB=b.mean(),Aonly=sum((a==0)&(b>0)),Bonly=sum((a>0)&(b==0)),
        same=sum(a==b),strictly_better=sum(a<b),strictly_worse=sum(a>b),maxgap=vals.max())
if __name__=='__main__':
    data=pd.read_csv(root/'paired.csv',float_precision='round_trip')
    with threadpool_limits(limits=1):
        rows=[dict(zip(['src','A','B','k'],k),**summarize(z)) for k,z in data.groupby(['src','A','B','k'])]
    pd.DataFrame(rows).to_csv(root/'bands.csv',float_format='%.10g',index=False)
    print('Calibrated',len(rows),'descriptive envelopes')
