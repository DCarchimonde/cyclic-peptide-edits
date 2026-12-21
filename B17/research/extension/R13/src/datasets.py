"""Design inputs only. No access to new test scores in fitting or calibration."""
from pathlib import Path
import sys,csv,json,hashlib
import numpy as np
from collections import Counter,defaultdict
D=Path(__file__).resolve().parents[1]
V=D/'Validation'; B=D/'bench'; K=D/'ki_source'
sys.path.insert(0,str(V/'src'))
import prepare as p
from sklearn.linear_model import Ridge
from sklearn.ensemble import ExtraTreesRegressor
from threadpoolctl import threadpool_limits
from design import sample
def load(f):return json.loads(f.read_text())
def save(f,x):
 f.parent.mkdir(exist_ok=True,parents=True);p.save(f,x)
def creader(path):
 with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def output(name,rows):
 with (B/'summary'/name).open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def estimator(tree):
 return ExtraTreesRegressor(n_estimators=128,max_features='sqrt',random_state=741,n_jobs=1) if tree else Ridge(alpha=10,solver='lsqr',tol=1e-9,max_iter=4000)
def fit(tr,ys,tree):
 m=estimator(tree)
 m.fit(p.matrix([k for k,i in tr]),[ys[i] for k,i in tr])
 if not tree:assert m.n_iter_[0]<4000
 return m
def scale(m,pairs,y):
 z=sum(pairs,[]);e=m.predict(p.matrix([k for k,i in z]))-np.array([y[i] for k,i in z])
 u=np.array([2*(1-.75*p.kernel([k for k,i in g])[0,1]) for g in pairs])
 return float(np.sqrt(np.mean((e[::2]-e[1::2])**2/u)))
def rank(m,g):
 keys=[k for k,i in g];pred=m.predict(p.matrix(keys));idx=np.argsort(-pred,kind='stable')
 return dict(ids=[g[i][1] for i in idx],keys=[p.digest(keys[i]) for i in idx],mu=pred[idx].tolist(),K=p.kernel([keys[i] for i in idx]).tolist())
def devfit(name,tr,pairs,ys,cores,tree=False):
 # training-only groups of size 3-8. All molecules sharing their scaffold leave together.
 pools=defaultdict(list)
 for k,i in tr:pools[cores[i]].append((k,i))
 hlist=sorted([h for h in pools if 3<=len(pools[h])<=8],key=p.digest)
 assert len(hlist)>=10
 data=[]
 for fold in range(5):
  drop=set(hlist[fold::5]);rest=[(k,i) for k,i in tr if cores[i] not in drop]
  assert not (set(i for k,i in rest)&{i for h in drop for k,i in pools[h]})
  m=fit(rest,ys,tree);sig=scale(m,pairs,ys)
  assert sig>0
  for j in range(fold,len(hlist),5):
   h=hlist[j];group=rank(m,sorted(pools[h],key=lambda t:p.digest(t[0])))
   x=sample(group,j,sig);yv=np.asarray([ys[i] for i in group['ids']])/sig
   z=x[:,:2].min(axis=1);base=yv[:2].max()
   pred=[float((x[:,0]-z).mean())]+[float((z-x[:,:k].min(axis=1)).mean()) for k in range(3,len(yv)+1)]
   obs=[float(base-yv[0])]+[float(yv[:k].max()-base) for k in range(3,len(yv)+1)]
   assert min(pred+obs)>=-1e-12
   data.append(dict(core=p.digest(h),fold=fold,ids=group['ids'],scale=sig,x=pred,y=obs))
 save(B/'development'/(name+'.json'),data)
 return len(data)
def old():
 p.check()
 for name in ['Papp','KSOL','HLM','MLM','Efflux','Papp_ET','BioSOL','BioHLM','BioER']:
  a=load(V/'inputs'/(name+'.json'));save(B/'input'/(name+'.json'),a)
  if name.startswith('Bio'):continue
  rows=p.roster('train.csv')
  tr=[(rows[i][0],i) for i in a['train_ids']];pairs=[[(rows[i][0],i) for i in g] for g in a['calibration_ids']]
  ys=p.observed('train.csv',a['column'],a['sign'],{i for k,i in tr+sum(pairs,[])})
  n=devfit(name,tr,pairs,ys,{i:h for k,h,i,s in rows},name=='Papp_ET')
  print(name,'development scaffolds',n,flush=True)
def past():
 prior=set((V/'overlap/old.txt').read_text().splitlines());assert len(prior)==27163
 for f in ['train.csv','test.csv','biogen.csv']:
  prior.update(p.digest(k) for k,h,i,s in p.roster(f) if k)
 return prior
def ki():
 p.check();prior=past();log=[]
 manifest={l.split()[1].split('/')[-1]:l.split()[0] for l in (K/'ki_SHA256SUMS.txt').read_text().splitlines()}
 assert len(manifest)==23
 for fname,sha in sorted(manifest.items()):
  file=K/'ki'/fname;assert p.sha(file)==sha
  name=file.stem.split('_')[0]
  # Structure-only eligibility. Do not read the supplied cliff flags or supplied partition.
  structures=[p.structure(row['smiles']) for row in creader(file)]
  keys=Counter(k for k,h in structures if k)
  pools=defaultdict(list);cnt=Counter()
  for i,(k,h) in enumerate(structures):
   if not k or not h:cnt['invalid']+=1
   elif keys[k]!=1:cnt['duplicated']+=1
   elif p.digest(k) in prior:cnt['historic']+=1
   else:pools[h].append((k,i))
  pools={h:sorted(g,key=lambda t:p.digest(t[0])) for h,g in sorted(pools.items())}
  targets=[g for h,g in pools.items() if 3<=len(g)<=8 and int(p.digest('B13|'+h),16)%2]
  pairs=[g for g in pools.values() if len(g)==2]
  tr=[x for h,g in pools.items() if len(g)!=2 and not (3<=len(g)<=8 and int(p.digest('B13|'+h),16)%2) for x in g]
  nde=sum(3<=len(g)<=8 for g in pools.values())-len(targets)
  count=dict(id=name,raw=len(structures),invalid=cnt['invalid'],duplicate=cnt['duplicated'],historical=cnt['historic'],train=len(tr),pairs=len(pairs),dev=nde,groups=len(targets),test=sum(map(len,targets)))
  assert len(structures)==sum(cnt.values())+len(tr)+2*len(pairs)+count['test']
  log.append(count)
  count['status']='eligible' if len(targets)>=10 and len(pairs)>=10 and nde>=10 and len(tr)>=80 else 'too_small'
  print(name,len(tr),len(pairs),nde,len(targets),count['status'],flush=True)
  if count['status']!='eligible':continue
  ix={i for k,i in tr+sum(pairs,[])};assert ix.isdisjoint({i for g in targets for k,i in g})
  assert not {structures[i][1] for i in ix}&{structures[i][1] for g in targets for k,i in g}
  # Only indices outside the test split can reach float() here.
  ys={i:float(row['y [pEC50/pKi]']) for i,row in enumerate(creader(file)) if i in ix}
  assert len(ys)==len(ix) and np.isfinite(list(ys.values())).all()
  m=fit(tr,ys,False);sig=scale(m,pairs,ys)
  if not sig>0:count['status']='zero_scale';continue
  d=dict(id=name,sigma=sig,targets=[rank(m,g) for g in targets],file=fname,sign=1,column='y [pEC50/pKi]',model='ridge',train_ids=[i for k,i in tr],calibration_ids=[[i for k,i in g] for g in pairs])
  save(B/'input'/(name+'.json'),d)
  assert devfit(name,tr,pairs,ys,{i:h for i,(k,h) in enumerate(structures)})==nde
  output('ki_rosters.csv',log)
 output('ki_rosters.csv',log)
def external():
 p.check()
 a=load(V/'inputs/Papp.json');rows=p.roster('train.csv')
 tr=[(rows[i][0],i) for i in a['train_ids']];pairs=[[(rows[i][0],i) for i in g] for g in a['calibration_ids']]
 ys=p.observed('train.csv',a['column'],1,{i for k,i in tr+sum(pairs,[])})
 m=fit(tr,ys,False);assert abs(scale(m,pairs,ys)-a['sigma'])<1e-10
 roster=creader(D/'external/final_roster.csv')
 G=defaultdict(list);blocks={};old=past();core={rows[i][1] for i in ys}
 for r in roster:
  assert p.digest(r['smiles'])==r['key'] and r['key'] not in old and r['core'] not in core
  i=int(r['group']);G[i].append((r['smiles'],int(r['activity_id'])));blocks[i]=r['document']
 assert len(set(r['key'] for r in roster))==len(roster)
 assert all(3<=len(g)<=8 for g in G.values())
 targets=[rank(m,G[i]) for i in sorted(G)]
 d=dict(id='ExternalPapp',sigma=a['sigma'],targets=targets,file='ChEMBL37',sign=1,column='standard_value',model='ridge',blocks=[blocks[i] for i in sorted(G)])
 save(B/'input/ExternalPapp.json',d);print('external Papp',len(G),len(roster),len(set(blocks.values())))
if __name__=='__main__':
 with threadpool_limits(limits=1):
  for meth in sys.argv[1:] or ['old','ki','external']:{'old':old,'ki':ki,'external':external}[meth]()
