"""Two-direction development replay with small reference libraries. No outside studies."""
from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from rdkit import rdBase
import multicentre_lock as L
from normalized_decision import probabilities,views,summarize

SEED=20261214131
def study(out):
    df=L.bank_data().reset_index(drop=True)
    assert set(df.source)==set(L.base.SOURCES)
    y=pd.read_csv(L.m.EDITS,usecols=['pair_id','variant_y']).set_index('pair_id').loc[df.pair_id,'variant_y'].to_numpy()
    rng=np.random.default_rng(SEED)
    g,s,h=L.matrices(df)
    # A balanced number of independent draws for each target sublibrary.
    designs=[]
    ledger=[]
    for team,target in df.groupby('source'):
        ref=df[df.source!=team]
        assert not set(ref.backbone)&set(target.backbone)
        assert not set(pd.concat([ref.parent_smiles,ref.variant_smiles]))&set(pd.concat([target.parent_smiles,target.variant_smiles]))
        pairs=np.stack([q for q in L.menus(ref) if len(q)==2])
        groups=ref.loc[pairs[:,0],'backbone'].values
        for protocol,q in target.groupby('protocol_id'):
            for rep in range(8):
                # Restrict the reference data before computing the alignment coefficient.
                b=rng.choice(np.unique(groups),12,replace=False)
                lib=pairs[[rng.choice(np.flatnonzero(groups==key)) for key in b]]
                f=ref.loc[np.sort(lib.ravel())]
                paths,alpha,_=L.choices(g,s,h,f,L.menus(q),df)
                for pol,order in paths.items():
                    ledger.append(dict(target=team,protocol=protocol,rep=rep,policy=pol,alpha=alpha,
                        bank=' '.join(df.pair_id[f.index[::2]]),order=' '.join(df.pair_id[order[:,0]])))
                designs.append((team,protocol,rep,L.menus(q),paths))
    out.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(ledger).to_csv(out/'orders.csv',index=False,float_format='%.12g')
    scores=[]
    for name,k in views(g,s,h):
        for team,protocol,rep,menus,paths in designs:
            for pol,order in paths.items():
                idx,start,p,_=probabilities(k,order,y[order[:,0]]-y[order[:,1]],menus)
                for r,(loss,hit) in summarize(y[idx],start,p).items():
                    scores.append((name,team,protocol,rep,pol,r,len(start),np.mean(loss),np.mean(hit)))
        print(name,flush=True)
    rows=pd.DataFrame(scores,columns=['view','target','protocol','draw','policy','rule','menus','regret','hit'])
    protocols=rows.groupby(['view','target','protocol','policy','rule'],as_index=False)[['regret','hit']].mean()
    tab=protocols.groupby(['view','target','policy','rule'],as_index=False)[['regret','hit']].mean()
    tab.to_csv(out/'scores.csv',index=False,float_format='%.12g')
    protocols.to_csv(out/'protocols.csv',index=False,float_format='%.12g')
    # Select one representation by the worst regret ratio across both directions,
    # averaging the three archived purchase policies equally.
    perf=tab.groupby(['view','target','rule']).regret.mean().unstack()
    choices=perf.div(perf.uniform,axis=0).groupby(level='view').max()
    choices.to_csv(out/'criterion.csv',float_format='%.12g')
    print(choices)
    print('Selected',choices.minimax.idxmin())
    print(perf.round(6))
if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('--out',type=Path,required=True)
    with rdBase.BlockLogs(),threadpool_limits(limits=1):study(ap.parse_args().out)
