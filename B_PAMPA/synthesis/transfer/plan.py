"""Build disjoint formula-choice sets. Only singleton responses enter the modelling API."""
import argparse,csv,hashlib,json,math,sys,urllib.request
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np, rdkit, sklearn, openpyxl, scipy
from rdkit import Chem, RDLogger, DataStructs
from rdkit.Chem import rdFingerprintGenerator, rdMolDescriptors as D, Descriptors, Crippen
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.model_selection import KFold,cross_val_predict
from scipy.special import ndtr

FILES={
 'brad':('brad1503990.xlsx','https://ndownloader.figshare.com/files/1503990','e8a66818609bbad6b9a67844cd98cf5d18098724b9f5fd8e0413aaf97775aa12'),
 'esol':('esol','https://raw.githubusercontent.com/deepchem/deepchem/455d07f3e17e880a4d980b5b0365e4a02b417e14/datasets/delaney-processed.csv','8c06a76f0c6487d29ab0f903e6a7a7139f189ab3c1178f159c8be8964602f189'),
 'lipo':('lipo','https://deepchemdata.s3.us-west-1.amazonaws.com/datasets/Lipophilicity.csv','aed41590cb30609d51d8e08ad3ff06495a76e80e211358801f596b10da69bacd')}
TAGS=('Alfa Aesar','PHYSPROP')
digest=lambda s:hashlib.sha256(s.encode()).hexdigest()
def checksum(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def save(path,data):
 path.write_text(json.dumps(data,indent=2,allow_nan=False,sort_keys=True)+'\n',encoding='utf8',newline='\n')
def load(src,cache,download=False):
 name,url,sha=FILES[src]
 p=cache/name
 if download and not p.exists():
  cache.mkdir(exist_ok=True,parents=True)
  response=urllib.request.urlopen(url,timeout=120).read()
  if hashlib.sha256(response).hexdigest()!=sha: raise ValueError('Changed source, use original snapshot '+sha)
  p.write_bytes(response)
 if checksum(p)!=sha:raise ValueError('Wrong input '+str(p))
 if src=='brad':
  wb=openpyxl.load_workbook(p,read_only=True,data_only=True)
  it=wb.active.values
  head=next(it)
  rows=[dict(zip(head,line)) for line in it]
  wb.close()
  return rows
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def utility(src,r):
 key=dict(brad='mpC',esol='measured log solubility in mols per litre',lipo='exp')[src]
 x=float(r[key])*(-1 if src=='lipo' else 1)
 if not math.isfinite(x):raise ValueError('Nonfinite historical label')
 return x
def identity(src,row):
 # No response fields are accessed during identity and group construction.
 if src=='brad' and row['donotuse']:return 'flagged'
 s=row['smiles']
 if not s or '.' in s:return 'multifragment_or_empty'
 m=Chem.MolFromSmiles(s)
 if not m or Chem.GetFormalCharge(m) or not any(a.GetAtomicNum()==6 for a in m.GetAtoms()):return 'unreadable_charged_or_no_carbon'
 return (Chem.MolToSmiles(m,False),Chem.MolToSmiles(m),D.CalcMolFormula(m),row.get('source'))
def partition(src,rows):
 raw=defaultdict(list)
 counts=Counter()
 formula_count=Counter()
 for i,row in enumerate(rows):
  tag=identity(src,row)
  if isinstance(tag,str):counts[tag]+=1;continue
  k,iso,formula,s=tag
  raw[k].append((i,iso,formula,s));formula_count[formula]+=1
 groups=defaultdict(list)
 training=[]
 for k,items in raw.items():
  i,_,f,_=items[0]
  if src=='brad':
   if formula_count[f]==1:training.append((k,i));continue
   if len(set(r[1] for r in items))>1:counts['conflicting_keys']+=1;continue
   ix=[[r[0] for r in items if r[3]==tag] for tag in TAGS]
   if any(len(x)!=1 for x in ix):counts['missing_or_multiple_tag_keys']+=1;continue
   groups[f].append((k,ix[0][0],ix[1][0]))
  elif len(items)==1:groups[f].append((k,i,i))
  else:counts['duplicate_keys']+=1
 if src!='brad':
  training=[(g[0][0],g[0][1]) for g in groups.values() if len(g)==1]
 counts['keys_before_filter']=len(raw)
 counts['eligible_binary_groups']=sum(len(g)==2 for g in groups.values())
 counts['eligible_unpaired_groups']=sum(len(g)==1 for g in groups.values())
 tests=[sorted(g,key=lambda r:digest(r[0])) for f,g in sorted(groups.items()) if len(g)>=3]
 testids=[i for g in tests for _,i,_ in g]
 assert len(set(testids))==len(testids)
 assert set(t[1] for t in training).isdisjoint(i for g in tests for _,a,b in g for i in [a,b])
 assert not {raw[k][0][2] for k,_ in training} & {raw[k][0][2] for g in tests for k,*_ in g}
 counts.update(raw_rows=len(rows),training=len(training),groups=len(tests),products=len(testids))
 return training, tests,counts
def descriptors(m):
 a=[t.GetAtomicNum() for t in m.GetAtoms()]
 return [Descriptors.MolWt(m),Crippen.MolLogP(m),Crippen.MolMR(m),D.CalcTPSA(m),D.CalcFractionCSP3(m),
 D.CalcNumRotatableBonds(m),D.CalcNumHeavyAtoms(m),D.CalcNumAromaticRings(m),D.CalcNumHBA(m),
 D.CalcNumHBD(m),D.CalcNumRings(m),D.CalcNumHeteroatoms(m),D.CalcNumBridgeheadAtoms(m),
 D.CalcNumSpiroAtoms(m),D.CalcNumAmideBonds(m),D.CalcNumAromaticHeterocycles(m),
 D.CalcNumAliphaticRings(m),sum(t.GetIsAromatic() for t in m.GetAtoms()),
 sum(t.GetDegree()==1 for t in m.GetAtoms()),sum(t.GetDegree()>=3 for t in m.GetAtoms()),
 *[a.count(i) for i in (6,7,8,9,15,16,17,35,53)]]
def generate(training,y,tests):
 x=np.array([descriptors(Chem.MolFromSmiles(k)) for k,_ in training])
 reg=ExtraTreesRegressor(n_estimators=128,min_samples_leaf=2,random_state=741,n_jobs=1)
 pred=cross_val_predict(reg,x,y,cv=KFold(5,shuffle=True,random_state=741))
 sigma=np.mean((y-pred)**2)**.5
 fp=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
 mols={k:Chem.MolFromSmiles(k) for g in tests for k,*_ in g}
 mu=dict(zip(mols,reg.fit(x,y).predict([descriptors(m) for m in mols.values()])))
 menus=[]
 for g in tests:
  g=sorted(g,key=lambda r:-mu[r[0]])
  k=g[0][0]
  leader=fp.GetFingerprint(mols[k])
  partners=[fp.GetFingerprint(mols[r[0]]) for r in g[1:]]
  sim=np.array(DataStructs.BulkTanimotoSimilarity(leader,partners))
  sd=sigma*(2*(1-.75*sim))**.5
  d=np.array([mu[r[0]]-mu[k] for r in g[1:]])
  z=d/sd
  gains=sd*np.exp(-.5*z*z)/(2*np.pi)**.5+d*ndtr(z)
  keys=sorted(set(MurckoScaffold.MurckoScaffoldSmiles(mol=mols[r[0]]) for r in g)-{''})
  menus.append(dict(lead=int(g[0][1]),pair=int(gains.argmax()+1),distant=int(sim.argmin()+1),
   first=[r[1] for r in g],second=[r[2] for r in g],mu=[round(float(mu[r[0]]),9) for r in g],
   value=round(float(max(gains)),11),tags=[digest(s)[:24] for s in keys]))
 cap=2*len(menus)
 for policy in ('whole_value','whole_count'):
  chosen=pack([len(r['first']) for r in menus],[r['value'] for r in menus],cap,policy=='whole_count')
  for i,r in enumerate(menus):r[policy]=i in chosen
 return float(sigma),menus

def pack(size,value,cap,by_count):
 dp={0:(0,0,())}
 for i,(n,v) in enumerate(zip(size,value)):
  for cost,(num,val,indices) in sorted(dp.items(),reverse=True):
   if cost+n>cap:continue
   option=(num+int(by_count),val+int(round(v*1e11)),indices+(i,))
   if cost+n not in dp or option[:2]>dp[cost+n][:2]:dp[cost+n]=option
 return set(dp[max(dp)][2])
def plan(cache,out,download):
 out.mkdir(exist_ok=True,parents=True)
 summary={}
 RDLogger.DisableLog('rdApp.*')
 for src in FILES:
  rows=load(src,cache,download)
  training,tests,stats=partition(src,rows)
  print(src,stats,flush=True)
  y=np.array([utility(src,rows[i]) for _,i in training])
  sigma,menus=generate(training,y,tests)
  save(out/(src+'.json'),menus)
  summary[src]=dict(counts=dict(stats),sizes=dict(Counter(len(g) for g in tests)),
   scale=sigma,plan=checksum(out/(src+'.json')),raw_sha=FILES[src][-1],
   fit_id_hash=digest(','.join(str(i) for k,i in training)))
 manifest=dict(protocol=checksum(Path('PROTOCOL.md')),code=checksum(Path('plan.py')),sources=summary,
  versions=dict(python=sys.version.split()[0],numpy=np.__version__,rdkit=rdkit.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,openpyxl=openpyxl.__version__))
 save(out/'manifest.json',manifest)
 print('plan sha256',checksum(out/'manifest.json'))
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--cache',type=Path,default=Path('cache'))
 p.add_argument('--out',type=Path,default=Path('cache/plans'))
 p.add_argument('--download',action='store_true')
 args=p.parse_args()
 plan(args.cache,args.out,args.download)
