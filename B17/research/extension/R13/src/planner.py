"""Paired directional calibration. Inputs: forecast summaries and training-only OOF records.
No raw file or evaluation score can be reached from the target argument."""
from pathlib import Path
import sys,json,numpy as np
from functools import lru_cache
from threadpoolctl import threadpool_limits
D=Path(__file__).resolve().parents[1]
B=D/'bench'
sys.path.insert(0,str(D/'Validation/src'))
import design
sys.path.insert(0,str(D/'checks'))
import independent13 as verify
def dump(x,p):p.write_text(json.dumps(x,sort_keys=True,allow_nan=False,separators=(',',':'))+'\n')
def load(p):return json.loads(p.read_text())
def rate(rows,arm):
 # Each scaffold contributes unit mass before local kernel weighting.
 idx=[];u=[];y=[];mass=[]
 for i,r in enumerate(rows):
  J=[0] if arm=='cost' else range(1,len(r['x']))
  for j in J:
   idx.append(i);u.append(r['x'][j]);y.append(r['y'][j]);mass.append(1/len(J))
 idx=np.array(idx);u=np.array(u);y=np.array(y);mass=np.array(mass)
 n=len(rows); assert n>=10 and np.all(u>=0) and np.all(y>=0)
 mu=np.bincount(idx,weights=mass*u,minlength=n)
 def mult(x):
  w=mass/(1+np.log((x+.01)/(u+.01))**2)
  den=np.bincount(idx,weights=w*u,minlength=n);num=np.bincount(idx,weights=w*y,minlength=n)
  def ratio(a,b,t):return np.divide(a+t,b+t,out=np.ones_like(a,dtype=float),where=b+t>1e-15)
  point=ratio(num.sum(),den.sum(),8*mu.mean())
  loo=ratio(num.sum()-num,den.sum()-den,8*(mu.sum()-mu)/(n-1))
  se=np.sqrt((n-1)/n*((loo-loo.mean())**2).sum())
  return float(point),float(se)
 return mult
def oracle(rows,k):
 # Each local action has a distinct read count. Strict ties retain the earliest action.
 g=len(rows);b=2*g
 choices=[[(a['reads'],a[k]) for a in group] for group in rows]
 z=np.full(b+1,-np.inf);z[0]=0;hist=[]
 for group in choices:
  y=np.full_like(z,-np.inf);p=np.full(len(z),-1,int)
  for idx,(j,v) in enumerate(group):
   if j>b:continue
   alt=z[:b+1-j]+v
   ok=alt>y[j:];y[j:][ok]=alt[ok];p[j:][ok]=idx
  z=y;hist.append(p)
 best=z[-1]; assert np.isfinite(best) and best>=-1e-10
 result=[]
 for h,group in zip(hist[::-1],choices[::-1]):
  j=int(h[b]);assert j>=0
  result.append(j);b-=group[j][0]
 result=result[::-1]; assert b==0
 check=verify.optimal(choices,2*g)[0]
 assert abs(check-best)<1e-8
 return result
def weighted_min(z,t,w):
 # Positive prices w multiply the contrast, not the probabilities.
 # r_baseline = z, r_proposed = t. Each group has M equiprobable draws.
 sel=np.where((z!=t)&(w[:,None]>0))
 if not len(sel[0]):return 0.
 x=np.r_[t[sel],z[sel]];prices=w[sel[0]]/z.size
 mass=np.r_[prices,-prices]
 idx=np.argsort(x,kind='stable');x=x[idx];m=mass[idx]
 loc=np.r_[0,np.flatnonzero(x[1:]!=x[:-1])+1];cuts=x[loc]
 c=np.cumsum(np.add.reduceat(m,loc),dtype=np.longdouble)
 assert abs(c[-1])<1e-10
 return float(min(0,c[0] if cuts[0]==0 else 0)+np.diff(cuts)@np.minimum(c[:-1],3*c[:-1]))
def new(doc,training,check=True):
 g=len(doc['targets'])
 costs=rate(training,'cost');gains=rate(training,'gain')
 samples=[];tab=[]
 for i,h in enumerate(doc['targets']):
  x=design.sample(h,i,doc['sigma']);samples.append(x)
  pair=np.min(x[:,:2],axis=1)
  rows=[]
  for j in [0]+list(range(2,x.shape[1]+1)):
   delta=pair-x[:,:(j or 1)].min(axis=1)
   assert np.all(delta<=1e-12) if j==0 else np.all(delta>=-1e-12)
   v=float(delta.mean())
   if j==2:p,e=1.,0.
   else:p,e=(costs if j==0 else gains)(abs(v))
   w=max(0.,p+(e if j==0 else -e))
   rows.append(dict(reads=j,nominal=v,point_price=p,se=e,stress_price=w,cal=v*p,stress=v*w))
  tab.append(rows)
 ref=np.array([x[:,:2].min(axis=1) for x in samples])
 out={};info={}
 for name,attr,weight in [('prefix','nominal',None),('cal','cal','point_price'),('stress','stress','stress_price')]:
  ids=oracle(tab,attr)
  chosen=[r[j] for r,j in zip(tab,ids)]
  sets=[list(range(a['reads'])) for a in chosen]
  assert sum(map(len,sets))==2*g
  assert 2*sum(not s for s in sets)==sum(max(0,len(s)-2) for s in sets)
  a=np.array([x[:,s or [0]].min(axis=1) for x,s in zip(samples,sets)])
  w=np.array([r[weight] if weight else 1. for r in chosen])
  val=weighted_min(ref,a,w)
  if check:
   # Alternative weighted Wasserstein identity. Exact independent oracle tested above.
   alt=verify.gain(ref,a,w)
   assert abs(val-alt)<1e-8,(val,alt)
  t0=weighted_min(ref,a,np.ones(g))
  info[name]=dict(minimum=val,unpriced_minimum=t0,weighted_mean=float(np.mean([r[attr] for r in chosen])),skips=sum(not s for s in sets))
  out[name]=[dict(weight=1.,sets=sets)]
  if name!='cal':
   guarded='new' if name=='stress' else 'guard'
   out[guarded]=[dict(weight=1.,sets=sets if val>1e-9 else [[0,1] for _ in sets])]
   info[guarded]=dict(accepted=val>1e-9,returned_minimum=max(0.,val) if val>1e-9 else 0.)
 return out,info,tab
def make(name):
 d=load(B/'input'/(name+'.json'))
 donor={'ExternalPapp':'Papp','BioHLM':'HLM','BioSOL':'KSOL','BioER':'Efflux'}.get(name,name)
 train=load(B/'development'/(donor+'.json'))
 assert not any(set(r['ids'])&{j for t in d['targets'] for j in t['ids']} for r in train) if name.startswith('CHEMBL') else True
 r,info,tab=new(d,train)
 prev=design.design(d)
 for k in ['whole','two','mean','robust','hit']:
  if k in prev['policies']:r[k]=prev['policies'][k]
 assert all(sum(map(len,s['sets']))==2*len(d['targets']) for mix in r.values() for s in mix)
 obj=dict(id=name,donor=donor,plans=r,gate=info,actions=tab,groups=prev['groups'],scale=d['sigma'],base_diagnostics=prev['certificates']['robust'])
 dump(obj,B/'plans'/(name+'.json'))
 print(name,'n',len(d['targets']),'stress skips',info['stress']['skips'],'margin',round(info['stress']['minimum'],6),'accept',info['new']['accepted'],flush=True)
if __name__=='__main__':
 with threadpool_limits(limits=1):
  for name in sys.argv[1:] or [p.stem for p in sorted((B/'input').glob('*.json'))]:make(name)
