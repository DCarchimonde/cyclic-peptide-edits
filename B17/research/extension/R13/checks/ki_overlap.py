"""Cross-target connectivity audit of frozen Ki decisions. Run from R13 root.
python -B checks/ki_overlap.py
Requires raw Ki CSVs, external/final_roster.csv, external/snap (for Papp sensitivity),
bench/input, bench/plans, NumPy, RDKit and sibling independent13.py.
Exclusions remove whole groups from scoring only. Lists are never reoptimized.
These subsets need not spend two reads per retained group on average.
"""
from pathlib import Path
import csv,json,hashlib,math
from collections import Counter
from functools import lru_cache
from itertools import chain
import numpy as np
from rdkit import Chem,rdBase
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
from independent13 import gain
B=Path('bench')
def sha(text):return hashlib.sha256(text.encode()).hexdigest()
def load(p):return json.loads(p.read_text())
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
@lru_cache(maxsize=None)
def key(smiles):
    m=Chem.MolFromSmiles(smiles)
    assert m is not None
    return sha(Chem.MolToSmiles(m,isomericSmiles=False,canonical=True))
@lru_cache(maxsize=None)
def scaf(smiles):
    text=Chem.MolToSmiles(Chem.MolFromSmiles(smiles),isomericSmiles=False,canonical=True)
    return MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(text))
def scored(d,y):
    plan=load(B/'plans'/(d['id']+'.json'))
    assert [g['ids'] for g in d['targets']]==plan['groups']
    r={}
    for name in ['new','two','guard','mean','whole','robust','hit']:
        a=plan['plans'][name]
        assert len(a)==1 and a[0]['weight']==1
        paid=a[0]['sets']
        assert len(paid)==len(d['targets']) and sum(map(len,paid))==2*len(paid)
        loss=[max(y[i] for i in g)-max(y[g[j]] for j in s or [0]) for s,g in zip(paid,plan['groups'])]
        r[name]=np.array(loss),np.array(list(map(len,paid)))
    return r
def effect(r,use,scale,a,b):
    x,s=r[a];y,t=r[b]
    x=x[use];y=y[use]
    return np.array([(x-y).mean(),(x==0).mean()-(y==0).mean(),gain(y/scale,x/scale),s[use].sum(),t[use].sum()])
def display(title,point,draws):
    lo,hi=np.percentile(draws,[2.5,97.5],axis=0)
    print(title,' '.join(f'{v:+.7f} [{l:+.7f},{h:+.7f}]' for v,l,h in zip(point,lo,hi)))
def main():
    if not __debug__:raise RuntimeError('Enable assertions.')
    papp=load(B/'input/ExternalPapp.json')
    ext={int(r['activity_id']):r for r in read(Path('external/final_roster.csv'))}
    extkeys={key(r['smiles']) for r in ext.values()}
    extcores={scaf(r['smiles']) for r in ext.values()}
    assert len(extkeys)==len(ext)==309
    assert all([key(ext[j]['smiles']) for j in g['ids']]==g['keys'] for g in papp['targets'])
    assert all(scaf(r['smiles'])==r['core'] and key(r['smiles'])==r['key'] for r in ext.values())
    tasks={}; allkeys=Counter(); train=set(); cal=set(); cores=Counter()
    print('RDKit',rdBase.rdkitVersion)
    for file in sorted((B/'input').glob('CHEMBL*.json')):
        d=load(file)
        tab=read(Path('ki_source/ki')/d['file'])
        test=set();ys={};members=[];tc=set()
        for g in d['targets']:
            k=[key(tab[i]['smiles']) for i in g['ids']]
            assert k==g['keys']
            h={scaf(tab[i]['smiles']) for i in g['ids']}
            assert len(h)==1 and tc.isdisjoint(h)
            tc.update(h)
            for i in g['ids']:ys[i]=float(tab[i]['y [pEC50/pKi]'])
            assert test.isdisjoint(k) and len(k)==len(set(k))
            test.update(k);members.append(set(k))
        allkeys.update(test);cores.update(tc)
        tr={key(tab[i]['smiles']) for i in d['train_ids']}
        ca={key(tab[i]['smiles']) for i in chain.from_iterable(d['calibration_ids'])}
        assert tr.isdisjoint(test) and ca.isdisjoint(test) and tr.isdisjoint(ca)
        train.update(tr);cal.update(ca)
        tasks[d['id']]=members,scored(d,ys),d['sigma']
    assert len(tasks)==19
    repeated={k for k,v in allkeys.items() if v>1}
    common=allkeys.keys()&extkeys
    print('Ki test slots / distinct connectivity keys / repeated keys / excess slots',sum(allkeys.values()),len(allkeys),len(repeated),sum(allkeys.values())-len(allkeys))
    print('Ki test multiplicities (targets per key -> key count)',sorted(Counter(allkeys.values()).items()))
    print('Ki test scaffold multiplicities',sum(cores.values()),len(cores),sorted(Counter(cores.values()).items()))
    print('Distinct Ki test keys found in a DIFFERENT target model training, calibration, union',len(allkeys.keys()&train),len(allkeys.keys()&cal),len(allkeys.keys()&(train|cal)))
    print('Papp vs Ki test unique overlap keys / Ki slots / scaffold intersection',len(common),sum(allkeys[k] for k in common),len(extcores&cores.keys()))
    print('Papp keys in Ki train / calibration / any partition',len(extkeys&train),len(extkeys&cal),len(extkeys&(train|cal|set(allkeys))))
    print('Ki groups intersecting Papp test',sum(bool(g&common) for m,_,_ in tasks.values() for g in m))
    print('Ki targets touched by other test targets',sum(any(g&repeated for g in m) for m,_,_ in tasks.values()))
    print('Effects: mean regret difference, hit-rate difference, least advantage. Seed 92817, 10000 draws.')
    for label,reject in [('all',set()),('shared_Ki_test',repeated),('shared_Ki_or_Papp_test',repeated|common),('shared_Ki_test_or_train_or_cal_or_Papp',repeated|common|train|cal)]:
        retained={}
        for tag,(members,r,sd) in tasks.items():
            use=np.array([g.isdisjoint(reject) for g in members])
            if use.any():retained[tag]=(r,use,sd)
        sizes=[int(v[1].sum()) for v in retained.values()]
        n=len(retained)
        print(label,'targets / groups / smallest target group count / retained candidate slots',n,sum(sizes),min(sizes),sum(len(g) for members,_,_ in tasks.values() for g in members if g.isdisjoint(reject)))
        print('retained groups by target',' '.join(f'{name}:{sum(v[1])}' for name,v in retained.items()))
        w=np.random.default_rng(92817).multinomial(n,np.full(n,1/n),size=10000)/n
        for a,b in [('new','two'),('mean','whole'),('new','guard')]:
            vals=np.array([effect(*row,a,b) for row in retained.values()])
            display(a+'-'+b,vals[:,:3].mean(axis=0),w@vals[:,:3])
            print('total reads',*vals[:,3:].sum(axis=0).astype(int),'targets with lower regret and fewer hits',int(((vals[:,0]<0)&(vals[:,1]<0)).sum()))
    src={int(z['activity_id']):z['standard_value'] for f in Path('external/snap').glob('*_*.json') for z in load(f)['activities']}
    y={i:math.asinh(float(src[i])*float(t['multiplier'])) for i,t in ext.items()}
    rr=scored(papp,y)
    for label,reject in [('shared_Ki_test',common),('shared_with_any_Ki_partition',common|train|cal)]:
        use=np.array([set(g['keys']).isdisjoint(reject) for g in papp['targets']])
        docs=np.array(papp['blocks'])[use]
        blocks=sorted(set(docs))
        m=len(blocks); n=int(use.sum())
        print('Papp excluding',label,'remaining groups / blocks / slots',n,m,sum(len(g['ids']) for g,x in zip(papp['targets'],use) if x))
        vals=effect(rr,use,papp['sigma'],'new','two')
        counts=np.random.default_rng(92817).multinomial(m,np.full(m,1/m),size=10000)
        weights=counts[:,[blocks.index(d) for d in docs]]
        w=weights/weights.sum(axis=1,keepdims=True)
        a=rr['new'][0][use]; b=rr['two'][0][use]
        gains=[gain(b/papp['sigma'],a/papp['sigma'],z*n) for z in w]
        draws=np.column_stack((w@(a-b),w@((a==0)*1.-(b==0)*1.),gains))
        display('Papp new-two',vals[:3],draws);print('total reads',*vals[3:].astype(int))
if __name__=='__main__':main()
