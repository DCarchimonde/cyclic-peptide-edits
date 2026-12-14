"""Independent study outside the quantitative split. Author-structure reconciliation."""
from pathlib import Path
from collections import defaultdict
import argparse,csv,json
import pandas as pd
import numpy as np
from rdkit import Chem,rdBase
from rdkit.Chem.rdMolDescriptors import CalcExactMolWt
from threadpoolctl import threadpool_limits
import reviewed_external as primary
from reviewed_external import L,S,DIR,m,base,bench,pa
SRC='2021_Golosov'
AUTHOR=m.ROOT/'cache/jm0c01505_si_002.csv'
PIN='aeb695671126b0d3ec0901e278d6d9e22ef279597f4b1f895bd9b090afa3b986'

def recover():
    if m.sha(AUTHOR)!=PIN or m.sha(m.RAW)!=m.LITE:raise ValueError('source')
    with AUTHOR.open() as file:
        rows=list(csv.reader(file))[1:]
    author={k.strip():m.canon(g) for k,g in rows}
    assert len(rows)==len(author)
    original={}
    vals={}
    for line in m.RAW.open():
        r=json.loads(line)['row']
        if r['Source']!=SRC:continue
        key=r['Original_Name_in_Source_Literature'].split('.')[-1]
        original[key]=m.canon(r['SMILES'])
        if key in ('2a','2b'):
            assert m.point(r)=='point'
            vals[key]=float(r['PAMPA'])
    assert vals=={'2a':-4.6,'2b':-5.1}
    discrep=sorted(k for k in original.keys()&author.keys() if original[k]!=author[k])
    assert discrep==['2a','2b','6a']
    candidates=defaultdict(dict)
    for label,g in author.items():
        if not g:continue
        for p,(n,b,c,_) in m.edits_for(g)[0].items():
            if (b,c) in m.ring_sites(g) and not m.eligible(Chem.MolFromSmiles(p)):
                candidates[p][g]=(label,n)
    eligible=[(p,b) for p,b in candidates.items() if len(b)>1]
    (p,opts),=eligible
    assert p not in author.values() and {item[0] for item in opts.values()}==set(vals)
    assert len({item[1] for item in opts.values()})==2
    z=[]
    for v,(name,n) in opts.items():
        mass=CalcExactMolWt(Chem.MolFromSmiles(v))
        printed=800.4744 if name=='2a' else 802.4900
        shift=-1.007825 if name=='2a' else 1.007825
        if abs(mass+shift-printed)>.001:raise ValueError('composition')
        z.append(dict(source=SRC,cluster=SRC,group_id=m.identity(SRC+p,'m'),
             pair_id=m.identity(SRC+p+v,'o'),backbone=m.identity(L.files._keys(p)[1],'b'),
             flat=m.identity(L.files._keys(p)[3],'flat'),parent='',variant=name,name=name,
             parent_name='inferred',complete=True,parent_smiles=p,variant_smiles=v,parent_n_idx=n))
    target=pd.DataFrame(z).sort_values('pair_id')
    return target,target.name.map(vals).to_numpy(),dict(author_rows=len(rows),mirror_rows=len(original),
          same_identifier_different_graph=discrep,eligible_menus=len(eligible),same_source_pair=sorted(vals),
          author_file=PIN,source_doi='10.1021/acs.jmedchem.0c01505.s002',measurements='Table 1, log Papp',
          precursor_observed=False,coefficient_source='Unlabelled menus of each donor only')

def main(out):
    out.mkdir(parents=True,exist_ok=True)
    f=S.check()
    ref=f[~f.source.isin(primary.EXCLUDE)].reset_index(drop=True)
    target,y,info=recover()
    info['overlap']=L.separation(ref,target)
    assert not any(info['overlap'].values())
    bank=L.bank_data()
    info['development_overlap']=L.separation(bank,target)
    assert not any(info['development_overlap'].values())
    f=pd.concat([ref,target],ignore_index=True)
    q=f.iloc[len(ref):]
    k,s,h=L.matrices(f)
    plans,a,pairs=L.choices(k,s,h,ref,L.menus(q),f,plus=True)
    bb=f.loc[pairs[:,0],'backbone'].values
    more,fixed,diagnosis=primary.oracle(k,s,h,L.menus(q),pairs,a,bb,plans)
    plans={**plans,**more}
    info.update(alpha=a,eligible_pairs=len(pairs),eligible_backbones=len(set(bb)),
                optimality={key:float(v) for key,v in diagnosis.items()})
    orders=[];scores=[]
    truth=S.observed(ref)
    for n in range(1,9):
        paths={z:o[:n] for z,o in plans.items()}
        paths['D_fixed']=fixed[n-1]
        for label,o in paths.items():
            assert not np.intersect1d(o,q.index).size
            for left,right in o:
                orders.append(dict(policy=label,cost=n*2,left=f.pair_id[left],right=f.pair_id[right]))
            vec=pa.decode(k,o,truth[o[:,0]]-truth[o[:,1]],q.index.to_numpy())
            best=abs(vec-vec.max())<=1e-7
            scores.append(dict(policy=label,cost=n*2,regret=y.max()-y[best].mean(),hit=(y[best]==y.max()).mean()))
    bench.save(out/'provenance.json',info)
    pd.DataFrame(orders).to_csv(out/'sets.csv',index=False)
    df=pd.DataFrame(scores)
    df.to_csv(out/'losses.csv',index=False)
    print(df.groupby('policy')[['regret','hit']].mean())

if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--out',type=Path,required=True)
    with rdBase.BlockLogs(),threadpool_limits(limits=1):main(arg.parse_args().out)
