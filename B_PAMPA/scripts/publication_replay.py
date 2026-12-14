"""Retrospective first-appearance replay. Run from B_PAMPA with the six pinned files."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np
import pandas as pd
from rdkit import rdBase
from threadpoolctl import threadpool_limits
from recovered_query import recover, primary, S, L, pa
from check_calendar import inputs as independent_inputs

# Electronic publication for articles. The patent uses the WO publication.
DATES = {
    '2013_CHUGAI': '2013-07-04',
    '2015_Wang': '2015-04-25',
    '2015_Marelli': '2015-04-27',
    '2016_Hickey': '2016-05-19',
    '2018_Lee': '2018-03-23',
    '2020_Le Roux': '2020-05-26',
    '2020_Barlow': '2020-07-20',
    '2021_Golosov': '2021-02-25',
    '2023_LExact': '2023-07-01',
    '2024_Ly': '2024-02-28',
    '2024_Thorpe': '2024-08-15',
}
POLICIES = ('greedy','exchange','leading')


def events(data):
    """One event per publication. No duplicate first appearances are possible here."""
    assert set(data.source)==set(DATES) and len(set(DATES.values()))==len(DATES)
    time=data.source.map(DATES)
    for target,date in sorted(DATES.items(),key=lambda r:r[1]):
        ref=data[time<date]
        q=data[data.source==target]
        assert q.cluster.nunique()==1
        new_team=q.cluster.iloc[0] not in set(ref.cluster)
        binary=ref[ref.groupby('group_id').pair_id.transform('size')==2]
        n=binary.backbone.nunique()
        info=dict(date=date,target=target,team=q.cluster.iloc[0],first_appearance=new_team,
                  prior_sources=ref.source.nunique(),binary=binary.group_id.nunique(),backbones=n,
                  connectivity=binary.flat.nunique(),test_menus=q.group_id.nunique(),
                  eligible=bool(new_team and n>=8))
        yield info,ref,q


def design(data,out):
    """Rebuild each kernel within the active publication prefix, preserving inventory order."""
    logs=[]; plans=[]; saved=[]
    for info,refs,query in events(data):
        logs.append(info)
        if not info['eligible']:
            continue
        assert not any(L.separation(refs,query).values())
        assert set(refs.cluster).isdisjoint(query.cluster)
        f=data.loc[refs.index.union(query.index)].reset_index(drop=True)
        q=f[f.source==info['target']]
        ref=f[f.source!=info['target']]
        k,state,nh=L.matrices(f)
        paths,alpha,pairs=L.choices(k,state,nh,ref,L.menus(q),f)
        assert set(paths)==set(POLICIES)
        for p in POLICIES:
            path=paths[p]
            assert path.shape==(8,2) and set(path.ravel())<=set(ref.index)
            assert f.backbone.iloc[path[:,0]].nunique()==8
            for t,(l,r) in enumerate(path,1):
                assert f.group_id[l]==f.group_id[r] and f.source[l]==f.source[r]
                plans.append(dict(target=info['target'],policy=p,slot=t,source=f.source[l],
                                  left=f.pair_id[l],right=f.pair_id[r],alpha=alpha))
        saved.append((f,q,paths,k))
    assert [x['target'] for x in logs if x['eligible']]==['2021_Golosov','2024_Thorpe']
    pd.DataFrame(logs).to_csv(out/'eligibility.csv',index=False)
    pd.DataFrame(plans).to_csv(out/'orders.csv',index=False,float_format='%.12g')
    return saved


def run(out):
    out.mkdir(parents=True,exist_ok=True)
    x=S.check()
    x=x[~x.source.isin(primary.EXCLUDE)].reset_index(drop=True)
    t,y,_=recover()
    data=pd.concat([x,t],ignore_index=True)
    plans=design(data,out)
    # Independent fingerprint parser and endpoint transcription, using the same graph definitions.
    inv,gram,ys=independent_inputs()
    lookup={key:i for i,key in enumerate(inv)}
    archive=pd.Series(np.r_[S.observed(x),y],index=data.pair_id)
    scores=[]
    for f,q,paths,k in plans:
        order_index=np.array([lookup[key] for key in f.pair_id])
        values=archive.loc[f.pair_id].to_numpy()
        K=gram[np.ix_(order_index,order_index)]
        Y=ys[0,order_index]
        np.testing.assert_allclose(values,Y,rtol=0,atol=1.e-12)
        np.testing.assert_allclose(k,K,rtol=0,atol=1.e-12)
        for n in range(1,9):
            for p in (*POLICIES,'uniform'):
                if p=='uniform':
                    pred=np.zeros(len(q))
                else:
                    pair=paths[p][:n]
                    delta=values[pair[:,0]]-values[pair[:,1]]
                    pred=pa.decode(k,pair,delta,q.index.to_numpy())
                    matrix=np.eye(len(f))[pair[:,0]]-np.eye(len(f))[pair[:,1]]
                    direct=K[q.index]@matrix.T@np.linalg.solve(matrix@K@matrix.T+.25*np.eye(n),matrix@Y)
                    np.testing.assert_allclose(pred,direct,rtol=0,atol=1.e-12)
                for ix in L.menus(q.reset_index(drop=True)):
                    g=q.iloc[ix]
                    assert len(ix)==2
                    r=g.iloc[0]
                    a,b=g.index
                    gap=values[a]-values[b]
                    margin=float(pred[ix[0]]-pred[ix[1]])
                    assert abs(gap)>1.e-7
                    hit=(.5 if abs(margin)<=1.e-7 else float(gap*margin>0))
                    scores.append(dict(policy=p,cost=2*n,cluster=r.cluster,source=r.source,backbone=r.backbone,
                                       group_id=r.group_id,signed_margin=margin*np.sign(gap),gap=abs(gap),
                                       hit=hit,regret=(1.-hit)*abs(gap)))
    df=pd.DataFrame(scores)
    assert len(df)==128
    estimates=S.reduce(df,c=['policy'])
    means=estimates.groupby('policy',as_index=False)[S.METRIC].mean()
    for filename,tab in [('panels',df),('teams',estimates),('means',means)]:
        tab.to_csv(out/(filename+'.csv'),index=False,float_format='%.12g')
    print('PUBLICATION_REPLAY_OK',len(plans),'teams',len(scores),'rows')


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    if not __debug__:
        raise RuntimeError('Enable assertions')
    with threadpool_limits(limits=1),rdBase.BlockLogs():
        run(args.out)
