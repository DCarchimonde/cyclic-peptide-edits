"""Reconstruct the contrasts and finite-set counts in Sections 9 to 13."""
from argparse import ArgumentParser
from pathlib import Path
import itertools
import json
from math import prod
import numpy as np
import pandas as pd

R=Path(__file__).resolve().parents[1]/'results/multicentre'
controls=['greedy','exchange','D_nested','D_fixed','random','uniform','radius']
def wide(name,key):
    tab=pd.read_csv(R/'reviewed'/(name+'.csv')).query("arm=='external'")
    return tab.pivot(index=key,columns='policy',values='regret')


def run():
    team=wide('clusters','cluster')
    budget=wide('budgets','cost')
    summary=wide('estimates','population')
    total=summary.loc['primary']
    np.testing.assert_allclose(team.mean().sort_index(),total.sort_index(),atol=1.e-11,rtol=0)
    np.testing.assert_allclose(budget.mean().sort_index(),total.sort_index(),atol=1.e-11,rtol=0)
    np.testing.assert_allclose(summary.leading,summary.leading_exact,rtol=0,atol=1.e-11)
    report={}
    for comp in controls:
        gap=team[comp]-team.leading
        residuals=[float(gap.drop(c).mean()) for c in team.index]
        report[comp]=dict(relative_reduction=1.-total.leading/total[comp],
            win_tie_loss=[int((gap>1.e-10).sum()),int((gap.abs()<=1.e-10).sum()),int((gap< -1.e-10).sum())],
            mean_gain=float(gap.mean()),single_scoring_deletion_range=[min(residuals),max(residuals)],
            budgets_won=[int(i) for i in budget.index if budget.leading[i]<budget[comp][i]-1.e-10])
    joint=(team.leading<team[['greedy','exchange','uniform']].min(axis=1)-1.e-10)
    report['teams_beating_volume_and_uniform']=team[joint].index.tolist()
    report['without_two_largest_gains']=dict(team.drop(index=['2024_Thorpe','Sherbrooke']).mean())
    report['influence_rule']='Drop the two largest improvements over greedy from scoring only, after observing the results.'
    inv=pd.read_csv(R/'lock/inventory.csv',keep_default_na=False).query("role=='eligible' and source!='2018_Kaneda'")
    b=inv[inv.groupby('group_id').pair_id.transform('size')==2]
    paths=pd.read_csv(R/'reviewed/orders.csv').query("arm=='external'")
    cert=pd.read_csv(R/'minimax/certificates.csv')
    assert set(cert.team)==set(team.index)==set(inv.cluster)
    for name,q in inv.groupby('cluster'):
        counts=b[b.cluster!=name].groupby('backbone').group_id.nunique()
        poly=np.array([1],dtype=np.int64)
        for n in counts:
            poly=np.convolve(poly,[1,n])
        rows=cert[cert.team==name].sort_values('cost')
        np.testing.assert_array_equal(rows.sets.to_numpy(),poly[1:9])
        assert (rows.actions==prod(q.groupby('group_id').size())).all()
        tx=paths[paths.held==name]
        for k in ['left','right']:
            cmp=tx.pivot_table(index='cost',columns='policy',values=k,aggfunc='first')
            assert cmp.leading.equals(cmp.leading_exact)
    ratios=cert.loc[cert.cost==16,'fraction']
    report['geometry']=dict(problems=len(cert),sets=int(cert.sets.sum()),min_median_max=[ratios.min(),ratios.median(),ratios.max()],
        max_radius_gap=float((cert.certified_upper-cert.certified_lower).max()),
        max_relative_radius_excess={p:float((cert[p]/cert.certified_lower-1.).max()) for p in ['leading','greedy','exchange']})
    calendar=pd.read_csv(R/'calendar/estimates.csv').query("field=='archive'").pivot(index='end',columns='policy',values='regret')
    report['calendar_uniform_best']=calendar.idxmin(axis=1).to_dict()
    return report


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--out',type=Path)
    args=p.parse_args()
    result=json.dumps(run(),indent=2,sort_keys=True,allow_nan=False)
    if args.out:
        args.out.write_text(result+'\n',encoding='utf-8')
    else:
        print(result)
