"""Evaluation after design lock. Only unweighted observations enter the primary test.
Raw source mode uses --raw. Offline mode reads the saved group-level regret files."""
import sys,csv,json,math,hashlib
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
D=Path(__file__).resolve().parents[1];B=D/'bench'
sys.path.insert(0,str(D/'checks'))
from independent13 import gain
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def load(p):return json.loads(p.read_text())
def verify():
 for ln in (D/'BEFORE_EVALUATION.sha256').read_text().splitlines():
  sha,name=ln.split('  ',1); assert sha==hashlib.sha256((D/name).read_bytes()).hexdigest(),name
def save(p,rows):
 p.parent.mkdir(exist_ok=True,parents=True)
 with p.open('w',newline='',encoding='utf-8') as f:
  w=csv.DictWriter(f,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
def observed(doc):
 if doc['id']=='ExternalPapp':
  records={int(r['activity_id']):r for r in read(D/'external/final_roster.csv')}
  val={int(r['activity_id']):r for f in sorted((D/'external/snap').glob('*_*.json')) for r in load(f)['activities']}
  scores={}
  for k,r in records.items():
   z=val[k]
   assert z['standard_type']=='Papp' and z['standard_relation']=='=' and z['standard_units']==r['unit'] and z['document_chembl_id']==r['document']
   scores[k]=math.asinh(float(z['standard_value'])*float(r['multiplier']))
 else:
  ki=doc['id'].startswith('CHEMBL')
  f=(D/'ki_source/ki' if ki else D/'Validation/raw')/doc['file']
  ix={j for t in doc['targets'] for j in t['ids']}
  scores={}
  for i,r in enumerate(read(f)):
   if i not in ix:continue
   x=float(r[doc['column']]);scores[i]=doc['sign']*(math.asinh(x) if doc['file']=='test.csv' else x)
 v=[np.array([scores[j] for j in t['ids']]) for t in doc['targets']]
 assert all(np.isfinite(z).all() for z in v)
 return v
def raw_loss(doc,q):
 vals=observed(doc);G=len(vals);records=[]
 for m,mix in q['plans'].items():
  assert abs(sum(row['weight'] for row in mix)-1)<1e-9
  for a,r in enumerate(mix):
   assert len(r['sets'])==G and sum(map(len,r['sets']))==2*G
   for i,(v,s) in enumerate(zip(vals,r['sets'])):
    assert not s or (s[0]==0 and len(s)>=2 and len(set(s))==len(s) and all(0<=u<len(v) for u in s))
    rec=dict(id=doc['id'],policy=m,component=a,weight=r['weight'],group=i+1,n=len(v),reads=len(s),skipped=int(not s),omitted=int(1 not in s),regret=float(v.max()-v[s or [0]].max()))
    records.append(rec)
 return records
def matrix(m,g,s,cuts,rows):
 z=np.zeros((g,len(cuts)));loss=np.zeros(g);om=np.zeros(g);reads=np.zeros(g)
 for r in rows:
  if r['policy']!=m:continue
  i=int(r['group'])-1;v=float(r['regret']);h=float(r['weight'])
  z[i]+=h*(v/s<=cuts);loss[i]+=h*v;om[i]+=h*int(r['omitted']);reads[i]+=h*int(r['reads'])
 assert abs(reads.sum()-2*g)<1e-8
 return z,loss,om,reads
def bootstrap(labels):
 _,code=np.unique(labels,return_inverse=True)
 k=code.max()+1
 a=np.random.default_rng(92817).multinomial(int(k),np.ones(k)/k,10000)
 v=a[:,code].astype(float);v/=v.sum(axis=1,keepdims=True)
 return v
def least(c,dx):
 area=c[...,:-1]*dx
 return area.sum(axis=-1)+2*np.minimum(area,0).sum(axis=-1)+np.minimum(c[...,0],0)
def analyze(f,raw,dest):
 d=load(f);name=d['id'];q=load(B/'plans'/f.name);G=len(d['targets']);si=d['sigma']
 assert q['groups']==[g['ids'] for g in d['targets']]
 if raw:
  rows=raw_loss(d,q);save(dest/'losses'/(name+'.csv'),rows)
 else:rows=read(B/'losses'/(name+'.csv'))
 cuts=np.unique([0.]+[float(r['regret'])/si for r in rows])
 dx=np.diff(cuts)
 mats={m:matrix(m,G,si,cuts,rows) for m in q['plans']}
 for m,(z,t,om,rr) in mats.items():
  c=z-mats['two'][0];b=mats['two'][1];g=least(c.mean(axis=0),dx)
  if len(q['plans'][m])==1:
   assert abs(gain(b/si,t/si)-g)<1e-8
  assert abs(np.dot(c.mean(axis=0)[:-1],dx)-(b-t).mean()/si)<1e-9
  pol.append(dict(id=name,policy=m,groups=G,reads=2*G,omissions=om.sum(),regret=t.mean(),hits=z[:,0].sum(),hit_rate=z[:,0].mean(),least=g,del_regret=(t-b).mean(),del_hit=(z[:,0]-mats['two'][0][:,0]).mean()))
 if name.startswith('CHEMBL'):return
 ref=mats['two'][0]
 for level,labels in [('group',np.arange(G))]+([('document',d['blocks'])] if name=='ExternalPapp' else []):
  W=bootstrap(labels);W=np.vstack([np.ones(G)/G,W])
  for m,n in [('new','two'),('robust','two'),('mean','whole'),('hit','two'),('new','prefix'),('new','guard'),('new','robust'),('new','hit'),('new','mean'),('new','cal')]:
   if n not in mats:continue
   A,ra=mats[m][:2];X,rb=mats[n][:2]
   c=A-X
   results={'regret_difference':W@(ra-rb),'hit_difference':W@c[:,0],'least_gain':least(W@c,dx)}
   for k,v in results.items():
    lo,hi=np.percentile(v[1:],[2.5,97.5])
    intervals.append(dict(id=name,unit=level,clusters=len(set(labels)),A=m,B=n,metric=k,estimate=v[0],low=lo,high=hi))
 if name in ['ExternalPapp','Papp']:
  for i,r in enumerate(q['actions']):
   for m in ['new','prefix','guard','stress','cal','robust']:
    if len(q['plans'][m])>1:continue
    s=q['plans'][m][0]['sets'][i];r2=mats['two'][1][i];rp=mats[m][1][i]
    a=next((v for v in r if len(s)==v['reads']),None) if s==list(range(len(s))) else None
    exp.append(dict(id=name,group=i+1,unit=labels[i],policy=m,ranks=' '.join(str(k+1) for k in s) if s else 'skip',change='skip' if not s else 'switch' if 1 not in s else 'expand' if len(s)>2 else 'keep',top2=r2,plan=rp,actual_gain=r2-rp,forecast_gain=a['nominal']*si if a else '',calibrated=a['cal']*si if a else '',stressed=a['stress']*si if a else ''))
def ki_summary():
 keys=sorted(set(r['id'] for r in pol if r['id'].startswith('CHEMBL')))
 db={(r['id'],r['policy']):r for r in pol}
 K=len(keys);assert K==19
 W=bootstrap(keys)
 for m in sorted(set(r['policy'] for r in pol)):
  for base in ['two','prefix','guard','mean','robust','hit']:
   if m==base or (base!='two' and m!='new'):continue
   if any((k,m) not in db or (k,base) not in db for k in keys): continue
   for field in ['regret','hit_rate','least']:
    v=np.array([db[k,m][field]-db[k,base][field] for k in keys])
    z=W@v;lo,hi=np.percentile(z,[2.5,97.5]);w=v*(-1 if field=='regret' else 1)
    # 'least' here is the paired difference between two separately minimized
    # scores relative to Top two, not the direct least gain between policies.
    summary.append(dict(A=m,B=base,metric=field,mean=v.mean(),low=lo,high=hi,win=sum(w>1e-10),tie=sum(abs(w)<=1e-10),loss=sum(w< -1e-10)))
if __name__=='__main__':
 verify()
 pol=[];intervals=[];summary=[];exp=[]
 dest=B if len(sys.argv)<3 else Path(sys.argv[2]).resolve()
 with threadpool_limits(limits=1):
  for f in sorted((B/'input').glob('*.json')):analyze(f,'--raw' in sys.argv, dest)
  ki_summary()
 for filename,data in [('policies',pol),('intervals',intervals),('ki_macro',summary),('movement',exp)]:
  save(dest/'summary'/(filename+'.csv'),data)
 print('policies',len(pol),'intervals',len(intervals),'Ki macro',len(summary))
