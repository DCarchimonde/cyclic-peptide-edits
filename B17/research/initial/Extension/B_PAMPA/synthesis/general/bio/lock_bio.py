"""Train and freeze public bioactivity schedules without evaluating held-out outcomes."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
SYN=ROOT.parents[1]
sys.path.insert(0,str(SYN/'advance'/'positions'))
from lock_site import features, Ridge, P, Chem, gen, DataStructs, np, json, csv, argparse, dump, ceiling, dual, risk, pack
from scipy.stats import qmc
from scipy.special import ndtri
from collections import defaultdict, Counter
from itertools import combinations
import math, urllib.request, time

DB={
'bace':('bace.csv','f3fb9ce90bada3e2bd6148b0df13f8f8145a357bf87df0dd5b391ede974fc737'),
'caco':('4259569.tab','447d9f1af487c06b080145a2361dbe45af5b27afc83e1a975dd29b9ea535d6ab'),
'ppbr':('6413140.tab','54c9520f4b6e04419b18bab7335583c3865d86fc53db40f74c2cff1577c8ec1b'),
'micro':('4266186.tab','4c9047dc1860cc05d5bdc09aa9cfef86a40740605c2ff06990b1fceb6085db9d'),
'hep':('4266187.tab','2c217f46600c22e107b72faa2bfb1d9bf799213aee47b601f6e0d6d73b68f274')}
files=[ROOT/'lock_bio.py',ROOT/'PROTOCOL.md',SYN/'advance/positions/lock_site.py',SYN/'advance/forest/forest.py',SYN/'transfer/plan.py']
def rowset(src,cache):
    filename,sha=DB[src]
    f=cache/filename
    url='https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/bace.csv' if src=='bace' else 'https://dataverse.harvard.edu/api/access/datafile/'+f.stem
    cache.mkdir(parents=True,exist_ok=True)
    if not f.exists():
        for i in range(3):
            try:
                res=urllib.request.urlopen(url,timeout=150).read()
                if len(res)<4096:raise OSError('response too short')
                f.write_bytes(res)
                break
            except OSError:
                if i==2:raise
                time.sleep(2)
    assert P.checksum(f)==sha
    with f.open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream,delimiter=',' if src=='bace' else '\t'))
def label(row,src):
    y=float(row['pIC50' if src=='bace' else 'Y'])
    assert math.isfinite(y)
    if src=='ppbr':return -y
    if src in ('micro','hep'):return -math.asinh(y)
    return y
def core(mol):
    return P.MurckoScaffold.MurckoScaffoldSmiles(mol=mol)
def roster(rows,mode):
    keys=defaultdict(list);used=0
    for i,row in enumerate(rows):
        if row.get('Species','Homo sapiens')!='Homo sapiens':continue
        used+=1
        s=row.get('mol',row.get('Drug',row.get('X')))
        if not s or '.' in s:continue
        mol=Chem.MolFromSmiles(s)
        if mol and any(a.GetAtomicNum()==6 for a in mol.GetAtoms()):
            keys[Chem.MolToSmiles(mol,False)].append(i)
    groups=defaultdict(list)
    for k,ids in keys.items():
        if len(ids)!=1:continue
        mol=Chem.MolFromSmiles(k)
        key=core(mol) if mode=='scaffold' else P.D.CalcMolFormula(mol)
        if key:groups[key].append((k,ids[0]))
    groups=[sorted(g,key=lambda v:P.digest(v[0])) for _,g in sorted(groups.items())]
    train=[g[0] for g in groups if len(g)==1]
    pairs=[g for g in groups if len(g)==2]
    tests=[g for g in groups if 3<=len(g)<=8]
    eligible=set(k for g in tests for k,i in g)
    assert len(eligible)==sum(map(len,tests))
    assert eligible.isdisjoint({k for k,i in train}|{k for g in pairs for k,i in g})
    info=dict(raw=len(rows),species=used,unique=sum(len(x)==1 for x in keys.values()),train=len(train),
              pairs=len(pairs),n=len(tests),products=len(eligible),size_counts=dict(Counter(map(len,tests))),
              large=sum(len(g)>8 for g in groups),train_hash=P.digest(str(train)),pair_hash=P.digest(str(pairs)))
    return train,pairs,tests,info

def fit(train,pairs,tests):
    fp=gen.GetMorganGenerator(radius=2,fpSize=2048)
    reg=Ridge(alpha=10,solver='lsqr',tol=1e-9,max_iter=2000).fit(
        features([Chem.MolFromSmiles(k) for k,_ in train]),[y for _,y in train])
    assert reg.n_iter_[0]<2000
    m=[Chem.MolFromSmiles(k) for g in pairs for k,_ in g]
    resid=np.array([y for g in pairs for k,y in g])-reg.predict(features(m))
    v=[fp.GetFingerprint(x) for x in m]
    d=np.array([2*(1-.75*DataStructs.TanimotoSimilarity(a,b)) for a,b in zip(v[::2],v[1::2])])
    scale=float(np.sqrt(np.mean((resid[::2]-resid[1::2])**2/d)))
    menus=[];all_options=[];ties=0
    for i,group in enumerate(tests):
        ms=[Chem.MolFromSmiles(k) for k,j in group];n=len(ms)
        raw=reg.predict(features(ms))
        rank=sorted(range(n),key=lambda j:-raw[j]);mu=raw[rank]
        ties+=int(mu[0]-mu[1]<1e-7)
        vs=[fp.GetFingerprint(ms[j]) for j in rank]
        sim=np.array([DataStructs.BulkTanimotoSimilarity(t,vs) for t in vs])
        ct=dual(ceiling(mu,sim,scale))
        L=np.linalg.cholesky(.75*sim+.25*np.eye(n))
        z=ndtri(np.clip(qmc.Sobol(n,scramble=True,seed=741+i).random_base2(12),1e-14,1-1e-14))@L.T*scale
        xy=mu+np.vstack([z,-z])
        values={(): (0,0)}
        for k in range(2,n+1):
            for c in combinations(range(1,n),k-1):
                a=(0,)+c
                gain=round(1e9*(xy[:,a].max(axis=1)-xy[:,0]).mean())
                values[a]=(gain,risk(ct,[])-risk(ct,a))
        assert len(values)==2**(n-1)
        tags=sorted({P.digest(core(x))[:24] for x in ms if core(x)})
        away=[[b for b in range(n) if b!=a and sim[a,b]<=min(sim[a,c] for c in range(n) if c!=a)+1e-12] for a in range(n)]
        menus.append(dict(idx=[group[h][1] for h in rank],tags=tags,away=away,two=[0,1]))
        all_options.append(values)
    for h in range(5):
        opts=[]
        for values in all_options:
            levels={}
            for a,(u,r) in values.items():
                score=(4-h)*u+h*r
                if len(a) not in levels or score>levels[len(a)][0]:levels[len(a)]=(score,a)
            opts.append(levels)
        for name,z in [('mix'+str(h),opts)]+([('whole',[{0:v[0],max(v):v[max(v)]} for v in opts])] if h==0 else []):
            selections=pack(z,2*len(menus))
            if selections is None:
                assert name=='whole';continue
            assert sum(map(len,selections))==len(menus)*2
            for g,p in zip(menus,selections):g[name]=p
        if h==0:
            for g,v in zip(menus,opts):g['pair']=v[2][1]
    return menus,dict(scale=scale,ties=ties,sets=sum(map(len,all_options)),whole='whole' in menus[0],
                      distinct_pair=sum(tuple(g['two'])!=tuple(g['pair']) for g in menus))
def lock(cache,out):
    P.RDLogger.DisableLog('rdApp.*');out.mkdir(exist_ok=True,parents=True)
    meta=dict(files={p.name:P.checksum(p) for p in files},sources=DB,tasks={})
    for src in DB:
        for mode in ['scaffold','formula']:
            r=rowset(src,cache);tr,pairs,tests,info=roster(r,mode)
            train=[(k,label(r[i],src)) for k,i in tr]
            cal=[[(k,label(r[i],src)) for k,i in g] for g in pairs]
            del r
            menus,detail=fit(train,cal,tests)
            task=src+'_'+mode
            path=out/(task+'.json');dump(path,menus)
            info.update(detail,sha=P.checksum(path))
            print(task,info['n'],info['products'],info['ties'],info['whole'],flush=True)
            meta['tasks'][task]=info
    P.save(out/'manifest.json',meta)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ('cache','out'):a.add_argument('--'+k,required=True,type=Path)
    q=a.parse_args(); lock(q.cache,q.out)
