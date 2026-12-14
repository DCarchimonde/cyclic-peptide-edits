"""Check support and signed margins for the published calendar policies."""
from argparse import ArgumentParser
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from rdkit import rdBase
from threadpoolctl import threadpool_limits
from check_calendar import BASE, inputs


def run(out):
    inv,k,y=inputs()
    meta=pd.DataFrame(inv).T.reset_index(names='id')
    groups=list(meta.groupby('group_id',sort=False))
    positions=dict(zip(meta.id,meta.index))
    orders=pd.read_csv(BASE/'orders.csv')
    estimates=pd.read_csv(BASE/'panels.csv')
    estimates=estimates.loc[(estimates.field=='archive')&
        (estimates.policy.isin(['greedy','exchange','leading']))].set_index(
        ['end','policy','cost','group_id'],verify_integrity=True)
    identity=np.eye(len(k))
    rows=[]; full=[]
    for end,paths in orders.groupby('end'):
        year=meta.source.str[:4].astype(int)
        first=year.groupby(meta.cluster).transform('min')
        pairs=np.stack([g.index.to_numpy() for _,g in groups if len(g)==2 and
                        year[g.index[0]]<=end])
        all_pairs=identity[pairs[:,0]]-identity[pairs[:,1]]
        gram=all_pairs@k@all_pairs.T
        for group,g in groups:
            if first[g.index[0]]<=end:
                continue
            i,j=g.index
            # Positive signed margin is correct. Sign is used only in the retrospective score.
            gap=abs(y[0,i]-y[0,j])
            v=(identity[i]-identity[j])*np.sign(y[0,i]-y[0,j])
            norm2=v@k@v
            d=all_pairs@k@v
            all_exact=d@np.linalg.pinv(gram,rcond=1.e-12)@d/norm2
            all_ridge=d@np.linalg.solve(gram+.25*np.eye(len(gram)),d)/norm2
            key=dict(end=end,target=g.source.iloc[0],group_id=group,
                     menu=g.parent_name.iloc[0] if g.source.iloc[0]=='2024_Thorpe' else '2a/2b')
            assert 0<=all_ridge<=all_exact+1.e-12 and all_exact<=1+1.e-12
            full.append(dict(**key,all_binary_pairs=len(pairs),squared_norm=norm2,
                             fraction_exact_span=all_exact,fraction_ridge_span=all_ridge))
            for (policy,cost),p in paths.groupby(['policy','cost']):
                if policy not in ('greedy','exchange','leading'):
                    continue
                a=identity[p.left.map(positions)]-identity[p.right.map(positions)]
                R=a@k@a.T+.25*np.eye(len(p))
                u=a@k@v
                c=np.linalg.solve(R,u)
                z=c@(a@y[0])
                hit=.5 if abs(z)<=1.e-7 else float(z>0)
                published=estimates.loc[end,policy,cost,group]
                assert abs(hit-published.hit)<1.e-12 and abs((1-hit)*gap-published.regret)<1.e-12
                observed=c@u/norm2
                assert 0<=observed<=all_ridge+1.e-12
                rows.append(dict(**key,policy=policy,cost=cost,gap=gap,margin=z,hit=hit,
                                 pair_fraction=observed,last_source=p.source.iloc[-1]))
    assert len(rows)==len(estimates)
    out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(rows).to_csv(out/'calendar_margins.csv',index=False,float_format='%.12g')
    pd.DataFrame(full).to_csv(out/'calendar_span.csv',index=False,float_format='%.12g')
    print('CALENDAR_MARGINS_OK',len(rows),'scores',len(full),'query and year combinations')


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    if not __debug__:
        raise RuntimeError('Assertions are required')
    with rdBase.BlockLogs(),threadpool_limits(limits=1):
        run(p.parse_args().out)
