"""Scenario analyses for matching regret and planning independent replication."""
import argparse
import itertools as it
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import nct,t

def solve(delta,sd,m,rho,ncomparators):
    # Equally weighted teams. Positive differences favor the proposed rule.
    sigma=sd*np.sqrt(rho+(1.-rho)/m)
    def power(n):
        return nct.sf(t.ppf(.975,n-1),n-1,np.sqrt(n)*delta/sigma)
    lo,hi=1,2
    while power(hi)<1.-.2/ncomparators:lo,hi=hi,2*hi
    while hi>lo+1:
        n=(hi+lo)//2
        if power(n)>=1.-.2/ncomparators:hi=n
        else:lo=n
    assert power(hi)>=1.-.2/ncomparators and (hi==2 or power(hi-1)<1.-.2/ncomparators)
    return dict(delta=delta,sd=sd,decisions=m,icc=rho,comparators=ncomparators,
                team_sd=sigma,teams=hi,per_comparison=power(hi),joint_lower=1-ncomparators*(1-power(hi)))

def main(src,out):
    out.mkdir(exist_ok=True,parents=True)
    plans=[solve(*args) for args in it.product([.02,.03,.05],[.1,.2],[5,10,20],[0.,.1,.3,.5],[2,3])]
    pd.DataFrame(plans).to_csv(out/'planning.csv',index=False,float_format='%.10g')
    df=pd.read_csv(src/'costs/fees.csv')
    fixed=df.query('policy=="panel_leading" and budget==2').regret.item()
    rows=[]
    for target in (.01,.02,fixed,.03,.04,.08):
        for (prior,policy),g in df.groupby(['prior','policy']):
            t0=g[g.regret<=target+1.e-10].sort_values(['spend','budget'])
            row=dict(target=target,prior=prior,policy=policy,attained=int(len(t0)>0))
            if len(t0):
                z=t0.iloc[0]
                row.update(cap=z.budget,reads=z.spend,regret=z.regret,cny=z.CNY_external)
            rows.append(row)
    pd.DataFrame(rows).to_csv(out/'equal_quality.csv',index=False,float_format='%.12g')
    print('PRECISION_OK',len(plans),len(rows))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--source',type=Path,default=Path(__file__).resolve().parents[1]/'results/value')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();main(a.source,a.out)
