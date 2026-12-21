"""One-way design export. The planner receives forecasts, keys and row indices, never test values."""
from sources import *
from collections import defaultdict, Counter
from functools import lru_cache
import json,csv,sys,math
import numpy as np
from rdkit import Chem, RDLogger, DataStructs
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
from rdkit.Chem import rdFingerprintGenerator as gen
from sklearn.linear_model import Ridge
from sklearn.ensemble import ExtraTreesRegressor
from scipy.sparse import csr_matrix
from threadpoolctl import threadpool_limits
RDLogger.DisableLog('rdApp.*')
tasks={'Papp':('Caco-2 Permeability Papp A>B',1),'KSOL':('KSOL',1),'HLM':('HLM CLint',-1),'MLM':('MLM CLint',-1),'Efflux':('Caco-2 Permeability Efflux',-1),
'BioSOL':('LOG SOLUBILITY PH 6.8 (ug/mL)',1),'BioHLM':('LOG HLM_CLint (mL/min/kg)',-1),'BioER':('LOG MDR1-MDCK ER (B-A/A-B)',-1)}
dest=R/'inputs'
def digest(k):return sha256(k.encode()).hexdigest()
def save(path,obj):path.write_text(json.dumps(obj,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n',encoding='utf8')
@lru_cache(None)
def structure(s):
 if not s or '.' in s:return '',''
 m=Chem.MolFromSmiles(s)
 if not m or not any(a.GetAtomicNum()==6 for a in m.GetAtoms()):return '',''
 k=Chem.MolToSmiles(m,False)
 return k,MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(k))
def roster(file):
 with (raw/file).open(encoding='utf-8-sig',newline='') as fh:
  return [(*structure(x['SMILES']),i,{c for c,v in x.items() if v.strip().lower() not in {'','na','n/a','nan','null','none'}}) for i,x in enumerate(csv.DictReader(fh))]
def observed(file,col,sign,allowed):
 # Test labels are never parsed. Biogen fit and calibration use disjoint IDs.
 assert file in ('train.csv','biogen.csv')
 with (raw/file).open(encoding='utf-8-sig',newline='') as fh:
  return {i:sign*(float(x[col]) if file=='biogen.csv' else math.asinh(float(x[col]))) for i,x in enumerate(csv.DictReader(fh)) if i in allowed}
fp=gen.GetMorganGenerator(radius=3,fpSize=4096)
simfp=gen.GetMorganGenerator(radius=2,fpSize=2048)
@lru_cache(None)
def desc(k):
 m=Chem.MolFromSmiles(k);return fp.GetCountFingerprint(m).GetNonzeroElements(),simfp.GetFingerprint(m)
def matrix(keys):
 cols=[];vals=[];ind=[0]
 for k in keys:
  a=desc(k)[0];cols.extend(a.keys());vals.extend(a.values());ind.append(len(cols))
 return csr_matrix((np.array(vals,float),cols,ind),shape=(len(keys),4096))
def kernel(keys):
 v=[desc(k)[1] for k in keys];return np.array([DataStructs.BulkTanimotoSimilarity(u,v) for u in v])
def build(name,meta,tr,pairs,targets,tree=False):
 train='biogen.csv' if name.startswith('Bio') else 'train.csv'
 known=tr+sum(pairs,[])
 index={x[1] for x in known}
 assert len(index)==len(known)
 if train=='biogen.csv':assert not index&{j for g in targets for k,j in g}
 y=observed(train,meta['column'],meta['sign'],index)
 assert len(y)==len(index) and np.isfinite(list(y.values())).all()
 if tree:
  name+='_ET'
  fit=ExtraTreesRegressor(n_estimators=128,max_features='sqrt',random_state=741,n_jobs=1)
 else:fit=Ridge(alpha=10,solver='lsqr',tol=1e-9,max_iter=4000)
 fit.fit(matrix([x for x,j in tr]),[y[j] for x,j in tr])
 if not tree:assert fit.n_iter_[0]<4000
 co=sum(pairs,[])
 resid=fit.predict(matrix([k for k,i in co]))-np.array([y[i] for k,i in co])
 denom=np.array([2*(1-.75*kernel([k for k,i in g])[0,1]) for g in pairs])
 scale=float(np.sqrt(np.mean((resid[::2]-resid[1::2])**2/denom)))
 assert scale>0
 groups=[]
 for g in targets:
  keys=[k for k,i in g];pred=fit.predict(matrix(keys));idx=np.argsort(-pred,kind='stable')
  ordered=[keys[i] for i in idx]
  groups.append(dict(ids=[g[i][1] for i in idx],keys=[digest(k) for k in ordered],mu=pred[idx].tolist(),K=kernel(ordered).tolist()))
 doc=dict(meta,id=name,model='extra_trees' if tree else 'ridge',sigma=scale,targets=groups,train_ids=[i for k,i in tr],calibration_ids=[[i for k,i in g] for g in pairs])
 save(dest/(name+'.json'),doc)
 print(name,len(tr),len(pairs),len(groups),sum(map(len,targets)),meta['removed_train_core'],round(scale,5),flush=True)
def prepare():
 check()
 assert sha(R/'overlap/old.txt')=='d87c3c17db67b8a1a6bc597194811ac0e8e7c7697923d7eb6ff8b2fe666b216a'
 old=set((R/'overlap/old.txt').read_text().splitlines())
 rows={f:roster(f) for f in sources}
 ex=Counter(k for f in ['train.csv','test.csv'] for k,h,i,q in rows[f] if k)
 bio=Counter(k for k,h,i,q in rows['biogen.csv'] if k)
 dest.mkdir(exist_ok=True)
 meta={}
 for name,(col,sign) in tasks.items():
  b=name.startswith('Bio')
  def pools(f):
   out=defaultdict(list);counts=Counter()
   for k,h,i,q in rows[f]:
    if col not in q:counts['missing']+=1;continue
    if not k or not h:counts['invalid_empty']+=1;continue
    if (bio if b else ex)[k]!=1:counts['duplicated']+=1;continue
    if digest(k) in old:counts['historical']+=1;continue
    if b and k in ex:counts['expansion']+=1;continue
    counts['remaining']+=1;out[h].append((k,i))
   return {h:sorted(g,key=lambda t:digest(t[0])) for h,g in sorted(out.items())},counts
  file='biogen.csv' if b else 'test.csv';test,stats=pools(file);train,tstats=(test,stats) if b else pools('train.csv')
  chosen={h:g for h,g in test.items() if 3<=len(g)<=8}
  dropped=0 if b else sum(len(g) for h,g in train.items() if h in chosen)
  pairs=[g for h,g in train.items() if len(g)==2 and h not in chosen]
  tr=[x for h,g in train.items() if h not in chosen and (len(g)==1 if b else len(g)!=2) for x in g]
  targets=list(chosen.values())
  assert set(h for h,g in train.items() if h not in chosen).isdisjoint(chosen)
  assert len({k for k,i in tr+sum(pairs,[])+sum(targets,[])})==len(tr)+2*len(pairs)+sum(map(len,targets))
  meta[name]=dict(column=col,sign=sign,file=file,train_n=len(tr),calibration_pairs=len(pairs),test_n=len(chosen),products=sum(map(len,targets)),removed_train_core=dropped,roster_filter=dict(stats),training_filter=dict(tstats),size_counts=dict(Counter(map(len,targets))))
  build(name,meta[name],tr,pairs,targets)
  if name=='Papp':build(name,meta[name],tr,pairs,targets,True)
 save(R/'roster.json',meta)
if __name__=='__main__':
 with threadpool_limits(limits=1):prepare()
