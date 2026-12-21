from rdkit import Chem,RDLogger
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
from collections import defaultdict,Counter
from functools import lru_cache
import csv,sys
RDLogger.DisableLog('rdApp.*')
@lru_cache(None)
def sf(k):return MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(k))
@lru_cache(None)
def sm(s):
 if not s or '.' in s:return ''
 m=Chem.MolFromSmiles(s)
 if m and any(a.GetAtomicNum()==6 for a in m.GetAtoms()):return Chem.MolToSmiles(m,False)
 return ''
def count(name,ss):
 c=Counter(sm(s) for s in ss)
 g=Counter(sf(k) for k,i in c.items() if i==1 and k)
 g.pop('',None)
 v=Counter(g.values())
 print(name,'raw,train,calib,groups,products',len(ss),v[1],v[2],sum(v[i] for i in range(3,9)),sum(i*v[i] for i in range(3,9)),flush=True)
def load(f,scol,targets=(),sep=','):
 with open(f,encoding='utf-8-sig',newline='') as o:
  d=csv.DictReader(o,delimiter=sep)
  targets=targets or d.fieldnames[4:]
  by={k:[] for k in targets}
  for r in d:
   for k in targets:
    if r[k].strip().lower() not in {'','na','n/a','nan','null','none'}:by[k].append(r[scol])
 for k,ss in by.items():count(k,ss)
if __name__=='__main__':load('ADME_public_set_3521.csv','SMILES')
