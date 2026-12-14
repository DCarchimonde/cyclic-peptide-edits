"""Reconstruct the response-blind structure table locally from pinned archives."""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import re
import pandas as pd
from rdkit import Chem,rdBase
from rdkit.Chem import rdMolDescriptors
from pair_chemistry import EDIT,ROOT,eligible,canonical,identity
from thorpe_panels import build as thorpe
from external_menus import point
from public_source_recheck import FILES
from formula_decision import SHA,digest

AMIDE=Chem.MolFromSmarts('[C;R](=[O])-[N;R]')
ROSTER='276a4920a3217d34ecff5592e87bdaf8ada8b396f0b9a0c74f1aa057fc7f53f4'


@lru_cache(None)
def signatures(s):
    """Connectivity of a molecule, each single demethylation and the stripped core."""
    m=Chem.MolFromSmiles(s)
    if not m:return set()
    for atom in m.GetAtoms():atom.SetAtomMapNum(0)
    positions=sorted({v[3] for v in m.GetSubstructMatches(EDIT)},reverse=True)
    out={Chem.MolToSmiles(m,isomericSmiles=False)}
    if positions:
        for subset in [[v] for v in positions]+[positions]:
            w=Chem.RWMol(m)
            for i in subset:w.RemoveAtom(i)
            Chem.SanitizeMol(w)
            out.add(Chem.MolToSmiles(w,isomericSmiles=False))
    return out


@lru_cache(None)
def structure(s):
    m=Chem.MolFromSmiles(s)
    if eligible(m):return None
    rings=[g for g in m.GetRingInfo().AtomRings() if len(g)>=9]
    n=sum(any(a in g and c in g for g in rings) for a,_,c in m.GetSubstructMatches(AMIDE))
    if n<3:return None
    return canonical(m),rdMolDescriptors.CalcMolFormula(m)


def numeric(s):
    return re.fullmatch(r'[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?',s.strip()) is not None


def audit(args):
    assert digest(args.roster)==ROSTER
    for name,p in [('litefold.jsonl',args.lite),('npmmp.csv',args.npmmp),('swe.csv',args.swe)]:
        assert sha256(p.read_bytes()).hexdigest()==FILES[name][1]
    assert sha256(args.golosov.read_bytes()).hexdigest()=='aeb695671126b0d3ec0901e278d6d9e22ef279597f4b1f895bd9b090afa3b986'
    assert sha256(args.ly.read_bytes()).hexdigest()=='d3e60e89e5d527cb0cf7514e42cba7983f4a70ca11db549c26619c19933c772c'
    roster=pd.read_csv(args.roster)
    assert roster.source.is_unique
    authors={row.source:set(row.keys.split()) for row in roster.itertuples()}
    assert all(len(authors[row.source])==row.n_authors for row in roster.itertuples())
    old=pd.read_csv(ROOT/'results/multicentre/author_clusters.tsv',sep='\t')
    historical=roster[roster.role=='historical']
    assert set(historical.source)==set(old.source)|{'2023_Hosono'} and len(old)==18
    past=set.union(*[authors[s] for s in historical.source])
    excluded={s for s in authors if authors[s]&past}
    ids={r.identifier.lower().strip():r.source for r in roster.itertuples()}
    old_dois=set(old.url.str.lower().str.split('doi.org/').str[-1])
    history=set(thorpe()[0].values())
    history.update(pd.read_csv(args.golosov,usecols=['SMILES String'])['SMILES String'].str.strip())
    history.update(pd.read_csv(args.ly,usecols=['SMILES'])['SMILES'])
    records=[]
    with args.lite.open() as lines:
        for line in lines:
            row=json.loads(line)['row']
            source=row['Source']
            assert source in authors
            if source in set(old.source):history.add(row['SMILES'])
            records.append(('lite',source,str(row['ID']),row['SMILES'],point(row)=='point','PAMPA'))
    for archive,path in [('swe',args.swe),('npmmp',args.npmmp)]:
        table=pd.read_csv(path,dtype=str,keep_default_na=False,
            usecols=['ID','Source','SMILES','Value','Assay','Endpoint','Standardized_Endpoint'])
        assert table.Assay.eq('PAMPA').all()
        for r in table.itertuples():
            key=r.Source.strip().lower()
            if key in old_dois:history.add(r.SMILES)
            records.append((archive,ids.get(key,key),r.ID,r.SMILES,numeric(r.Value),
                            r.Endpoint.strip()+' / '+r.Standardized_Endpoint.strip()))
    block=set()
    for s in sorted(history):block.update(signatures(s))
    assert len(block)==7771
    counts=Counter(a for a,*_ in records)
    assert counts==dict(lite=7298,swe=3985,npmmp=3767)
    candidate=[]
    for archive,source,key,s,valid,endpoint in records:
        if not valid or source in set(historical.source):continue
        q=structure(s)
        if q:candidate.append((archive,source,'p_'+key,endpoint,s,*q))
    data=pd.DataFrame(candidate,columns=['archive','source','pair_id','endpoint','raw','variant_smiles','formula'])
    data=data[~data.duplicated(['archive','source','variant_smiles'],keep=False)].copy()
    data['group_id']=[identity(s+f,'f') for s,f in zip(data.source,data.formula)]
    pre=data[data.groupby(['archive','source','group_id']).pair_id.transform('size').between(2,12)]
    assert set(pre.source)<=set(authors)
    assert set(pre[pre.archive=='npmmp'].source)<=set(pre[pre.archive=='swe'].source)
    funnel=pre.groupby(['archive','source'],as_index=False).agg(pre_groups=('group_id','nunique'),pre_options=('pair_id','size'))
    funnel['shared_keys']=funnel.source.map(lambda s:len(authors[s]&past))
    # The SWE release supersedes the older NPMMP table for these purposes.
    data=data[(data.archive!='npmmp')&data.source.isin(set(authors)-excluded)].copy()
    data=data[~data.raw.map(lambda s:bool(signatures(s)&block))]
    data=data[~data.variant_smiles.duplicated(keep=False)].copy()
    data=data[data.groupby('group_id').pair_id.transform('size').between(2,12)]
    assert data.groupby('source').endpoint.nunique().max()==1
    assert data.source.nunique()==6 and data.group_id.nunique()==16 and len(data)==40
    assert not any(authors[s]&authors[t] for s,t in combinations(data.source.unique(),2))
    assert not any(signatures(s)&block for s in data.variant_smiles)
    frozen=data[['source','group_id','pair_id','variant_smiles']].sort_values(['source','group_id','pair_id'])
    frozen.to_csv(args.metadata,index=False,lineterminator='\n')
    assert digest(args.metadata)==SHA
    kept=data.groupby(['archive','source'],as_index=False).agg(groups=('group_id','nunique'),options=('pair_id','size'))
    audit=funnel.merge(kept,how='left',on=['archive','source']).fillna(0)
    audit[['groups','options']]=audit[['groups','options']].astype(int)
    audit.to_csv(args.audit,index=False,lineterminator='\n')
    print('Archive rows',dict(counts),'blocked connectivities',len(block),'metadata SHA256',SHA)
    print(audit[audit.options>0].to_string(index=False))


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--metadata',type=Path,required=True)
    p.add_argument('--roster',type=Path,required=True)
    p.add_argument('--audit',type=Path,required=True)
    p.add_argument('--lite',type=Path,default=ROOT/'data/raw/litefold_pampa.jsonl')
    p.add_argument('--swe',type=Path,default=ROOT/'cache/swePAMPA.csv')
    p.add_argument('--npmmp',type=Path,default=ROOT/'cache/b60/PAMPA.csv')
    p.add_argument('--golosov',type=Path,default=ROOT/'cache/jm0c01505_si_002.csv')
    p.add_argument('--ly',type=Path,default=ROOT/'data/raw/ly2024_smiles.csv')
    if not __debug__:raise RuntimeError('Enable assertions')
    with rdBase.BlockLogs():audit(p.parse_args())
