"""Independent replay of external outcomes from the R13 root.
python checks/reviewer.py > reviewer.log
Inputs: frozen lists, external/ with raw ChEMBL snapshot, ki_source/ki with Ki CSVs.
Outputs are printed, with no modification to source data or policies.
"""
from pathlib import Path
from collections import Counter,defaultdict
import json,csv,math,hashlib
import numpy as np
from independent13 import gain

p=Path('bench/plans')
s=Path('external')

def table(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def papp():
    assert hashlib.sha256((s/'final_roster.csv').read_bytes()).hexdigest()=='6d17ab11cd45f5e44a5730fa84fb640904033596375020e9458e4a2e771c84b2'
    rows=table(s/'final_roster.csv')
    source={}
    for src in sorted((s/'snap').glob('*_*.json')):
        for a in json.loads(src.read_text())['activities']:
            assert int(a['activity_id']) not in source
            source[int(a['activity_id'])]=a
    scores={};meta={};grp=defaultdict(set)
    for row in rows:
        idx=int(row['activity_id'])
        a=source[idx]
        assert a['assay_chembl_id']==row['assay'] and a['document_chembl_id']==row['document']
        assert a['standard_type']=='Papp' and a['standard_relation']=='=' and a['standard_units']==row['unit']
        factor={'nm/s':.1,'ucm/s':1.,"10'-6 cm/s":1.,'10^-6 cm/s':1.}[a['standard_units']]
        assert float(row['multiplier'])==factor
        assert idx not in scores
        scores[idx]=math.asinh(float(a['standard_value'])*factor)
        assert scores[idx]>0
        meta[idx]=row['document']
        grp[int(row['group'])].add(idx)
    assert len(scores)==309 and len(grp)==68 and len(set(meta.values()))==39
    return scores,meta,grp

def summarize(file):
    d=json.loads(file.read_text());task=d['id']
    groups=d['groups']; n=len(groups);sigma=float(d['scale'])
    assert sigma>0
    assert len(set(i for g in groups for i in g))==sum(map(len,groups))
    assert all(3<=len(g)<=8 for g in groups)
    if task=='ExternalPapp':
        y,docs,parts=papp()
        assert len(groups)==68 and all(set(g)==parts[j+1] for j,g in enumerate(groups))
        assert all(len({docs[i] for i in g})==1 for g in groups)
        blocks=[docs[g[0]] for g in groups]
    else:
        t=table(Path('ki_source/ki')/(task+'_Ki.csv'))
        y={i:float(t[i]['y [pEC50/pKi]']) for g in groups for i in g}
        blocks=None
    regret={}
    for k,plans in d['plans'].items():
        assert len(plans)==1 and plans[0]['weight']==1
        sets=plans[0]['sets']
        assert len(sets)==n and sum(map(len,sets))==2*n
        r=[]
        for g,j in zip(groups,sets):
            assert not j or (0 in j and len(j)>1 and len(set(j))==len(j) and 0<=min(j)<=max(j)<len(g))
            if k=='two':assert j==[0,1]
            if k in ['new','cal','guard','stress','prefix']:assert j==list(range(len(j)))
            r.append(max(map(y.__getitem__,g))-max(y[g[i]] for i in (j or [0])))
        regret[k]=np.array(r)
    assert all(np.isfinite(x).all() for x in regret.values())
    return regret,sigma,blocks

def measure(r,sigma,a,b):
    # Column order: mean regret change, hit rate change, least advantage.
    return np.array([(r[a]-r[b]).mean(),
                     (r[a]==0).mean()-(r[b]==0).mean(),
                     gain(r[b]/sigma,r[a]/sigma)])

def show(label,vals,draws):
    ci=np.percentile(draws,[2.5,97.5],axis=0)
    print(label,'  '.join('%.9f [%.9f %.9f]'%(v,l,h)
                             for v,l,h in zip(vals,*ci)),flush=True)

def compare(r,sigma,a,b,blocks):
    n=len(r[a]); keys=sorted(set(blocks));m=len(keys)
    idx=np.array([keys.index(k) for k in blocks])
    rng=np.random.default_rng(92817)
    counts=rng.multinomial(m,np.full(m,1/m),size=10000)[:,idx]
    norm=counts.sum(axis=1,keepdims=True)
    assert (norm>0).all()
    w=counts/norm
    base=r[b]/sigma;plan=r[a]/sigma
    effects=np.column_stack((w@(r[a]-r[b]),w@((r[a]==0)*1.-(r[b]==0)*1.),
                    [gain(base,plan,z*n) for z in w]))
    return effects

def stats(a,b):
    return tuple(int(v) for v in ((a<b).sum(),(a>b).sum(),(a==b).sum()))

def run():
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    r,s,blocks=summarize(p/'ExternalPapp.json')
    print('Columns: mean regret difference, hit rate difference, least gain.')
    for policy in ('two','new','robust','mean','whole','hit','prefix','guard','cal','stress'):
        print('Papp',policy,'regret %.9f'%r[policy].mean(),'hits',int((r[policy]==0).sum()),'vs two',*measure(r,s,policy,'two'),'WLT',stats(r[policy],r['two']))
    print('Papp unique blocks',len(set(blocks)))
    for a,b in [('new','two'),('new','robust'),('new','hit'),('new','guard'),('mean','whole'),('robust','two'),('hit','two')]:
        show('Papp doc '+a+'-'+b,measure(r,s,a,b),compare(r,s,a,b,blocks))
        if a=='new' and b=='two':
            show('Papp group '+a+'-'+b,measure(r,s,a,b),compare(r,s,a,b,list(range(len(blocks)))))
            z=[]
            for key in sorted(set(blocks)):
                z.append(measure({k:v[np.asarray(blocks)!=key] for k,v in r.items()},s,a,b))
            print('Papp leave-document-out min max',np.min(z,axis=0),np.max(z,axis=0))
    tags=sorted([f.stem for f in p.glob('CHEMBL*.json')])
    tasks={tag:summarize(p/(tag+'.json')) for tag in tags}
    assert len(tags)==19
    print('Ki:',len(tags),'targets,',sum(len(r['two']) for r,_,_ in tasks.values()),'groups.',flush=True)
    for method in ('two','new','guard','hit','robust','mean','whole','stress'):
        rates=np.array([[v[method].mean(),(v[method]==0).mean()] for v,_,_ in tasks.values()])
        print('Ki target-average regret and exact hit rate',method,*rates.mean(axis=0))
    pattern=sum(v['mean'].mean()<v['whole'].mean() and (v['mean']==0).sum()<(v['whole']==0).sum() for v,_,_ in tasks.values())
    print('Ki lower mean, fewer hits for Flexible vs Whole',pattern,'of',len(tags))
    for tag,(r,s,_) in tasks.items():
        print(tag,len(r['two']),*measure(r,s,'new','two'),'WLT',stats(r['new'],r['two']))
    m=len(tags); w=np.random.default_rng(92817).multinomial(m,np.full(m,1/m),size=10000)/m
    gains={}
    for a,b in [('new','two'),('robust','two'),('hit','two'),('mean','two'),('whole','two'),('prefix','two'),('guard','two'),('cal','two'),('stress','two'),('new','guard'),('new','robust'),('new','hit'),('new','prefix'),('mean','whole')]:
        z=np.array([measure(r,s,a,b) for r,s,_ in tasks.values()])
        show('Ki target '+a+'-'+b,z.mean(axis=0),w@z)
        if b=='two':gains[a]=z
        if a=='new' and b=='two':
            print('Ki least positive,negative,tied',stats(np.zeros(m),z[:,2]))
            print('Ki prediction regret diff negative,positive,tied',stats(z[:,0],np.zeros(m)))
    for a in ['guard','robust','hit','prefix']:
        z=gains['new']-gains[a]
        show('Ki diff vs two in new minus '+a,z.mean(axis=0),w@z)
if __name__=='__main__':run()
