"""Compare the structural keys of candidates within and between the Papp test sets.
Optional --wang 4259569.tab. The SHA-pinned raw Wang source can be taken from
https://dataverse.harvard.edu/api/access/datafile/4259569 (no label imputation).
"""
import argparse,csv,json,hashlib,itertools
from pathlib import Path
from rdkit import Chem
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
p=argparse.ArgumentParser()
p.add_argument('--base',default='B17',type=Path)
p.add_argument('--orig',default='orig',type=Path)
p.add_argument('--wang',type=Path)
p.add_argument('--out',default=Path(__file__).resolve().parent,type=Path)
arg=p.parse_args()
R=arg.base/'R13'
E=arg.base/'E17'
def read(f,sep=','):
 with f.open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h,delimiter=sep))
def load(f):return json.loads(f.read_bytes())
def digest(s):return hashlib.sha256(s.encode()).hexdigest()
def structure(smiles):
 k=Chem.MolToSmiles(Chem.MolFromSmiles(smiles),isomericSmiles=False)
 c=MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(k))
 assert c and k
 return digest(k),digest(c)
panels={}
def append(name,keys,cores,docs=None):
 assert len(keys)==len(set(keys))
 panels[name]=(set(keys),set(cores),docs)
 print(name,len(keys),len(set(cores)),len(docs) if docs else '-')
if arg.wang:
 assert hashlib.sha256(arg.wang.read_bytes()).hexdigest()=='447d9f1af487c06b080145a2361dbe45af5b27afc83e1a975dd29b9ea535d6ab'
 test=read(arg.wang,'\t')
 bio=arg.orig/'Extension/B_PAMPA/synthesis/general/bio'
 plans=load(bio/'frozen/caco_scaffold.json')
 obs=[r for r in read(bio/'out/bygroup.csv') if r['task']=='caco_scaffold']
 keys,cores=[],[];wang_hashes=[]
 assert len(plans)==len(obs)==43
 for plan,l in zip(plans,obs):
  vals=[]
  for idx in plan['idx']:
   k,c=structure(test[idx]['Drug'])
   assert plan['tags']==[c[:24]]
   keys.append(k);cores.append(c)
   wang_hashes.append((idx,k,c))
   vals.append(float(test[idx]['Y']))
  for method in ('mix0','whole','two','pair'):
   loss=max(vals)-max(vals[k] for k in plan[method] or [0])
   assert abs(loss-float(l[method]))<1e-9
 arg.out.mkdir(parents=True,exist_ok=True)
 with (arg.out/'wang_keys.csv').open('w',encoding='utf-8',newline='') as f:
  w=csv.writer(f,lineterminator='\n')
  w.writerow(['row','connectivity_sha256','scaffold_sha256']);w.writerows(wang_hashes)
else:
 snapshot=read(Path(__file__).resolve().parent/'wang_keys.csv')
 keys=[r['connectivity_sha256'] for r in snapshot]
 cores=[r['scaffold_sha256'] for r in snapshot]
 assert len(keys)==189 and len(set(cores))==43
append('Wang',keys,cores)
assert set(keys)<=set((R/'Validation/overlap/old.txt').read_text().splitlines())
data=read(R/'Validation/raw/test.csv')
keys=[];cores=[]
for g in load(R/'bench/input/Papp.json')['targets']:
 for idx,key in zip(g['ids'],g['keys'],strict=True):
  k,c=structure(data[idx]['SMILES'])
  assert k==key
  cores.append(c);keys.append(k)
append('Papp',keys,cores)
for name,f in [('ExternalPapp',R/'external/final_roster.csv'),('PappStrict',E/'strict/final_roster.csv'),('PappExtra',E/'m15/transfer/final_roster.csv')]:
 keys=[];cores=[];docs=set()
 for r in read(f):
  k,c=structure(r['smiles'])
  assert k==r['key'] and c==digest(r['core'])
  keys.append(k);cores.append(c);docs.add(r['document'])
 append(name,keys,cores,docs)
arg.out.mkdir(parents=True,exist_ok=True)
with (arg.out/'overlap.csv').open('w',encoding='utf-8',newline='') as f:
 w=csv.writer(f,lineterminator='\n')
 w.writerow(['panel_A','panel_B','shared_test_connectivity_keys','shared_test_scaffolds','shared_ChEMBL_documents'])
 for a,b in itertools.combinations(panels,2):
  counts=[len(x&y) if x and y else '' for x,y in zip(panels[a],panels[b])]
  w.writerow([a,b,*counts]);print(a,b,*counts)
