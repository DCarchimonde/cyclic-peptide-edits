"""Existing-material fee scenario. Counts represent alternatives, never cumulative purchases."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

def run(source,out):
    out.mkdir(parents=True,exist_ok=True)
    df=pd.read_csv(source/'budget/budgets.csv').query('arm=="external" and price=="1"').copy()
    safe=pd.read_csv(source/'protected/budgets.csv').query('arm=="external" and price=="1"').copy()
    safe['policy']='protected_'+safe.policy+'_'+safe.radius.astype(str)
    base=pd.read_csv(source/'baselines/budgets.csv').query('experiment=="external"').rename(columns={'cost':'budget'})
    base=base.assign(spend=base.budget,prior='flat')
    base.policy='panel_'+base.policy
    cols=['prior','policy','budget','spend','regret','hit']
    tab=pd.concat([x[cols] for x in (df,safe,base)],ignore_index=True)
    tab['CNY_internal']=tab.spend*500
    tab['CNY_external']=tab.spend*800
    # Compare against the one-pair rule at every larger cap, without requiring full spend.
    fixed=tab.query('policy=="panel_leading" and budget==2').iloc[0]
    tab['loss_minus_fixed_pair']=tab.regret-fixed.regret
    tab.to_csv(out/'fees.csv',index=False,float_format='%.12g')
    # Consistency of repeated-provenance reductions, with omitted clusters scored only.
    safe=pd.read_csv(source/'protected/teams.csv').query('arm=="external" and price=="1" and prior=="NH"')
    reference=pd.read_csv(source/'budget/per_team.csv').query('arm=="external" and price=="1" and prior=="NH" and policy=="reference"')
    rows=[]
    for (policy,radius),g in safe.groupby(['policy','radius']):
        a=g.sort_values('team').reset_index(drop=True)
        z=reference.sort_values('team').reset_index(drop=True)
        assert len(a)==8 and (a.team==z.team).all()
        for other,b in [('free',a.baseline),('paid_reference',z.regret)]:
            gain=b-a.regret
            omits=(gain.sum()-gain)/7
            rows.append(dict(policy=policy,radius=radius,other=other,gain=gain.mean(),min_loo=omits.min(),
                             max_loo=omits.max(),win=sum(gain>1.e-9),tie=sum(abs(gain)<=1.e-9),loss=sum(gain< -1.e-9)))
    pd.DataFrame(rows).to_csv(out/'influence.csv',index=False,float_format='%.12g')
    s=pd.read_csv(source/'scale/partial_curves.csv').query('policy=="partial_bound"').copy()
    s['CNY_external']=s.spent*800
    s['loss_recovered_by_partial_use']=s.regret_full_only-s.regret
    s['additional_charge_for_update']=0
    assert s.loss_recovered_by_partial_use.min()>-1.e-10
    s.to_csv(out/'scale_fees.csv',index=False,float_format='%.12g')
    print('VALUE_FEES',len(tab),len(rows),len(s))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--source',type=Path,default=Path(__file__).resolve().parents[1]/'results/value')
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    run(args.source,args.out)
