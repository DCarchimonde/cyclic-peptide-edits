"""B124. Reconstruct distinct, within-publication PAMPA choices from public records.

Only availability flags and structures reach the design step. No predicted or
imputed permeability enters a menu. Donor archives are processed separately.
"""
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
import io,json
import pandas as pd
import numpy as np
from rdkit import Chem,rdBase
from pair_chemistry import ROOT,identity,canonical,edits_for,eligible,EDIT
import support_design as base
import external_files as files
import npmmp_screen as npmmp
import thorpe_panels as thorpe

RAW=ROOT/'data/raw/litefold_pampa.jsonl'
LITE='af478487cffd11d79d0554662fccff40d4bdba9377d70d9ea6087a46db33db20'
EDITS=ROOT/'results/pairs/edits.csv'
LY=ROOT/'data/raw/ly2024_smiles.csv'
LY_SHA='d3e60e89e5d527cb0cf7514e42cba7983f4a70ca11db549c26619c19933c772c'
SWE=ROOT/'cache/swePAMPA.csv'
SWE_SHA='349f1bccff2b00f0534d54ddbdcaa4239c54b2224192366c62cf708258be69dc'
OLD=['2015_Bockus_2','2015_Wang','2018_Lee','2020_Le Roux']
LEX='2023_LExact'
TH='2024_Thorpe'
def sha(p):
    return sha256(p.read_bytes()).hexdigest()

def point(r):
    if str(r.get('Detection_Limit_1') or '').strip() or str(r.get('Detection_Limit_2') or '').strip():
        return 'limit'
    try:
        if not -10<float(r['PAMPA'])<-4:return 'boundary'
        if str(r.get('T_PAMPA') or '').strip() and float(r['T_PAMPA'])<=0:return 'transmission'
        return 'point'
    except (TypeError,ValueError):
        return 'nonnumeric'

def canon(s):
    m=Chem.MolFromSmiles(s)
    if eligible(m):return None
    for a in m.GetAtoms():a.SetAtomMapNum(0)
    return canonical(m)

def projections():
    if sha(RAW)!=LITE or sha(LY)!=LY_SHA or sha(SWE)!=SWE_SHA:raise ValueError('Source hash')
    db=defaultdict(dict)
    def add(src,g,key,name,status):
        if g:
            if g in db[src]:status='duplicate'
            db[src][g]=(str(key),str(name),status)
    with RAW.open(encoding='utf8') as f:
        for line in f:
            r=json.loads(line)['row']
            src=r['Source']
            if src in base.SOURCES:continue
            label=r['Original_Name_in_Source_Literature']
            status=point(r)
            if src=='2015_Wang':
                status='limit' if int(label.split('.')[-1]) in (12,16,29,30,31,46,49,50,59,60) else 'point'
            add(src,canon(r['SMILES']),r['ID'],label,status)
    ly=pd.read_csv(LY,usecols=['Compound #','SMILES'])
    reference={canon(g):k for k,g in ly.itertuples(index=False,name=None)}
    for g,(i,label,status) in db['2024_Ly'].items():
        if label in ['14c','14d','18c','18d','19c','19d'] and reference[g]!=label:raise ValueError(label)
    z=pd.read_csv(io.BytesIO(npmmp._download()[0]),usecols=['SMILES','Original_ID','Link'],dtype=str)
    for i,r in z.iterrows():
        if '2023.184196' in str(r.Link):add(LEX,canon(r.SMILES),i+1,r.Original_ID,'point')
    if len(db[LEX])<14:raise ValueError('Missing LExact series')
    graphs,sites=thorpe.build()
    for k,g in graphs.items():add(TH,g,k,k,'point')
    t=pd.read_csv(SWE,usecols=['ID','SMILES','Original_ID','Link'],dtype=str)
    for r in t[t.Link.str.lower().str.contains('d4sc02758b',na=False)].itertuples():
        add(TH,canon(r.SMILES),r.Original_ID,r.Original_ID,'point')
    return db

@lru_cache(None)
def ring_sites(v):
    m=Chem.MolFromSmiles(v)
    return {(i[2],i[3]) for i in m.GetSubstructMatches(EDIT)
            if any(len(c)>=9 and set(i[j] for j in (0,2,4,5))<=set(c)
                   for c in m.GetRingInfo().AtomRings())}

def build():
    rows=[]
    for src,index in sorted(projections().items()):
        menus=defaultdict(dict)
        for g in sorted(index):
            for p,(n,b,c,_) in edits_for(g)[0].items():
                if (b,c) in ring_sites(g) and not eligible(Chem.MolFromSmiles(p)):
                    menus[p][g]=n
        for p,opts in sorted(menus.items()):
            if len(opts)<2:continue
            if len(set(opts.values()))!=len(opts):raise ValueError('Not distinct sites')
            bb=files._keys(p)[1]
            pid,pname,_=index.get(p,('','inferred',''))
            for v,n in sorted(opts.items()):
                if files._keys(v)[1]!=bb:raise ValueError('Backbone changes')
                vid,vname,qc=index[v]
                rows.append(dict(source=src,group_id=identity(src+p,'m'),pair_id=identity(src+p+v,'o'),
                    backbone=identity(bb,'b'),parent=pid,variant=vid,name=vname,parent_name=pname,status=qc,
                    parent_smiles=p,variant_smiles=v,parent_n_idx=n))
    out=pd.DataFrame(rows)
    out['complete']=out.status.eq('point').groupby(out.group_id).transform('all')
    return out.sort_values(['source','group_id','pair_id'],ignore_index=True)

if __name__=='__main__':
    with rdBase.BlockLogs():
        data=build()
        for (src,p),g in data.groupby(['source','parent_name']):
            print(src,p,' '.join(g.name+':'+g.status))
