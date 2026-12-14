"""Attribution on the unaltered order sheets. No additional model fitting."""
from pathlib import Path
import pandas as pd
import numpy as np
from lock_site import home
from evaluate import interval,table
import argparse

def decompose(folder):
    t=pd.read_csv(folder/'allocations.csv',dtype={'orders':str},keep_default_na=False)
    x=pd.read_csv(home/'out/bygroup.csv')
    results=[]; detail=[]
    for s in ['site','aq']:
        saved=x[x.src==s].pivot(index='group',columns='arm',values='regret')
        sub=t[t.src==s]
        reg=sub.pivot(index='group',columns='arm',values='regret')
        assert np.allclose(saved.top2,reg.two)
        for a in ['mix0','mix1','mix2','mix3','mix4','whole','two']:
            d=sub[sub.arm==a].set_index('group').sort_index()
            m=d.paid.between(2,d.n-1)
            prior=saved.prior.to_numpy()
            masked=np.where(m,prior,d.regret)
            share=((masked-d.regret).sum()/(prior-d.regret).sum())
            assert (d.regret<=prior+1e-8).all()
            detail.append(dict(src=s,arm=a,initial=np.mean(prior),masked=masked.mean(),observed=d.regret.mean(),share=share,
                        partial=m.sum(),improved=(m&(d.regret<prior-1e-8)).sum()))
            if a!='mix0':continue
            for control in ['two','whole','mix4','random_pair','far']:
                v=(d.regret-(reg if control in reg else saved)[control]).to_numpy()
                b=d.block.to_numpy()
                lo,hi=interval(v,b)
                left=[np.mean(v[b!=j]) for j in np.unique(b)]
                results.append(dict(src=s,relative_to=control,delta=v.mean(),lo=lo,hi=hi,best_leave_one=min(left),worst_leave_one=max(left),
                             wins=(v < -1e-8).sum(),losses=(v>1e-8).sum(),ties=(np.abs(v)<=1e-8).sum()))
    table(folder/'shares.csv',detail)
    table(folder/'contrasts.csv',results)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--folder',type=Path,required=True)
    decompose(a.parse_args().folder)
