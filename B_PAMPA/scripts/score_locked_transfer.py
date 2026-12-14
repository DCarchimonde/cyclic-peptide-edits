"""B122. Evaluate every B120 external choice without fitting a model."""
from pathlib import Path
from hashlib import sha256
import argparse
import io
import json
import re

import numpy as np
import pandas as pd
from rdkit import Chem

import design_benchmark as bench
import transfer_freeze as protocol
from secondary_seal import SOURCE_SHA
import npmmp_screen as data

PIN='9c184cd82baaeb61da45ff11b5252fcbf89ac3faee7478e317c061d60eac8597'
COMMIT='3a931e69d76bae15d8ff113fbf87c55ab5a3eaee'
METRICS=['regret','hit']
COND=['donor','policy']
UNITS=['backbone_id','family','parent']
def family(smiles):
    mol=Chem.MolFromSmiles(smiles)
    ix=[a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum()==6 and a.GetTotalNumHs()==3
        and a.GetDegree()==1 and a.GetNeighbors()[0].GetAtomicNum()==7 and a.GetNeighbors()[0].IsInRing()]
    new=Chem.RWMol(mol)
    for j in sorted(ix,reverse=True):new.RemoveAtom(j)
    Chem.SanitizeMol(new)
    return sha256(Chem.MolToSmiles(new).encode()).hexdigest()[:14]

def locked_inputs(folder):
    if bench.digest(folder/'lock.json')!=PIN:raise ValueError('Wrong freeze')
    for path,expected in json.loads((folder/'lock.json').read_bytes()).items():
        if bench.digest(folder/path)!=expected:raise ValueError(path)
    a=pd.read_csv(folder/'choices.csv')
    b=pd.read_csv(folder/'options.csv')
    q=a.merge(b,on=['panel','pair_id'],validate='many_to_one')
    key=COND+['cost','panel']
    if len(q)!=672 or len(q.drop_duplicates(key+['pair_id']))!=672:raise ValueError('Missing decisions')
    np.testing.assert_allclose(q.groupby(key).probability.sum(),1.,atol=1.e-12,rtol=0)
    rows,how=data._download()
    if sha256(rows).hexdigest()!=SOURCE_SHA:raise ValueError('Changed source')
    z=pd.read_csv(io.BytesIO(rows),dtype=str,keep_default_na=False)
    z.index+=1
    ids=sorted(set(b.parent_record)|set(b.variant_record))
    z=z.loc[ids].copy()
    if not (len(z)==z.Original_ID.nunique()==14 and z.Assay.str.strip().eq('PAMPA').all()
        and z.Endpoint.str.strip().eq('Minus_Log Peff').all() and z.Standardized_Endpoint.str.strip().eq('Log Peff').all()):raise ValueError('Source fields')
    y=z.Standardized_Value.astype(float)
    raw=z.Value.str.extract(r'^\s*([\d.]+)\s*±\s*([\d.]+)\s*$').astype(float)
    if raw.isna().any().any() or not np.allclose(y,-raw[0],atol=1.e-12,rtol=0):raise ValueError('Sign, censoring or transcription')
    q['parent']=q.parent_record.map(z.Original_ID)
    q['option']=q.variant_record.map(z.Original_ID)
    names=z.SMILES.map(family)
    q['family']=q.parent_record.map(names)
    if not q.family.eq(q.variant_record.map(names)).all() or q.family.nunique()!=2:raise ValueError('Alternative grouping')
    q['y']=q.variant_record.map(y)
    return q

def score(frame):
    a=frame.copy()
    u=frame.loc[frame.policy=='greedy'].copy()
    u['policy']='uniform'
    u['probability']=1/u.groupby(COND+['panel','cost']).pair_id.transform('size')
    a=pd.concat((a,u))
    a['gap']=a.groupby('panel').y.transform('max')-a.y
    a['regret']=a.probability*a.gap
    a['hit']=a.probability*(a.gap<=1.e-7)
    curves=a.groupby(COND+UNITS+['cost'])[METRICS].sum().reset_index()
    panels=curves.groupby(COND+UNITS)[METRICS].mean().reset_index()
    summaries=[]
    for rule,by in [('backbone','backbone_id'),('parent','parent'),('all_ring_N','family')]:
        mean=panels.groupby(COND+[by])[METRICS].mean().groupby(level=[0,1]).mean()
        for (d,k),row in mean.iterrows():
            summaries.append(dict(weighting=rule,donor=d,policy=k,**row.to_dict(),
                                delta=mean.loc[(d,protocol.MAIN),'regret']-row.regret))
    return pd.DataFrame(summaries),panels,curves

def run(out,folder):
    q=locked_inputs(folder)
    means,panels,curves=score(q)
    # Supplementary Table 1 defines the primary values. In the thesis figure
    # ML43 is 7.52 and ML42 is 6.47. ML03 is a parent only and cancels.
    alt=q.copy()
    alt.loc[alt.option=='ML43','y']=-7.52
    sensitivity=score(alt)[0]
    a=means[(means.weighting=='backbone')&means.policy.isin(bench.ANCHORS)]
    out.mkdir(parents=True,exist_ok=False)
    for key,frame in dict(means=means,panels=panels,curves=curves,figure_sensitivity=sensitivity).items():
        frame.to_csv(out/(key+'.csv'),index=False,lineterminator='\n')
    bench.save(out/'status.json',dict(phase='B122',lock_sha256=PIN,commit=COMMIT,
            units=3,broader_families=2,parents=6,options=14,unique_records=14,
            primary_wins=int((a.delta<0).sum()),comparisons=4,external_superiority=bool((a.delta<0).all()),
            script=bench.digest(__file__),sha256={p.name:bench.digest(p) for p in sorted(out.iterdir())}))
    print(means.round(5).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',required=True,type=Path)
    p.add_argument('--lock',type=Path,default=bench.base.ROOT/'transfer_freeze')
    a=p.parse_args()
    run(a.out,a.lock)
