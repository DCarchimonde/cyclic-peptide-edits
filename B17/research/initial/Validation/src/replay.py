"""Evaluate the immutable plans. CSV output contains no individual compound IDs or recommendations."""
from sources import *
from collections import Counter
import numpy as np, pandas as pd
import json,csv,math,sys
from threadpoolctl import threadpool_limits
def lock():
 for l in (R/'BEFORE_SCORES.sha256').read_text().splitlines():
  h,p=l.split('  ')
  assert sha(R/p)==h,p
def scores():
 check()
 records=[]
 for f in sorted((R/'frozen').glob('*.json')):
  d=json.loads(f.read_text());e=json.loads((R/'extra'/f.name).read_text());name=d['id']
  assert d['groups']==e['groups']
  with (raw/d['file']).open(encoding='utf-8-sig',newline='') as z:
   need={i for g in d['groups'] for i in g}
   v={i:float(a[d['column']]) for i,a in enumerate(csv.DictReader(z)) if i in need}
  for pol,sched in {**d['policies'],**e['policies']}.items():
   for l,row in enumerate(sched):
    assert sum(len(s) for s in row['sets'])==(0 if pol=='initial' else 2*len(d['groups']))
    for i,(s,group) in enumerate(zip(row['sets'],d['groups'])):
     assert not s or (s[0]==0 and len(s)>=2)
     x=np.array([v[j] for j in group]);y=d['sign']*(np.arcsinh(x) if d['file']=='test.csv' else x)
     regret=float(y.max()-y[s or [0]].max())
     records.append(dict(id=name,policy=pol,draw=l,w=row['weight'],group=i+1,n=len(group),reads=len(s),miss_second=int(1 not in s),sigma=d['sigma'],regret=regret))
 return pd.DataFrame(records)
def output(q,o):
 o.mkdir(exist_ok=True,parents=True)
 def save(n,v):pd.DataFrame(v).to_csv(o/(n+'.csv'),index=False,float_format='%.14g')
 save('group',q)
 pts=[];areas=[];ranges=[];examples=[]
 for task,data in q.groupby('id'):
  n=int(data.group.max());si=data.sigma.iloc[0]
  cuts=np.unique(np.r_[0.,data.regret.to_numpy(),si/2])
  assert len(data.sigma.unique())==1 and si>0
  z={}
  for tag,local in data.groupby('policy'):
   mat=np.zeros((n,len(cuts)))
   np.add.at(mat,(local.group.to_numpy()-1,np.searchsorted(cuts,local.regret)),local.w.to_numpy())
   assert np.max(abs(mat.sum(axis=1)-1))<1e-11
   z[tag]=(mat@cuts,np.cumsum(mat,axis=1))
  rng=np.random.default_rng(92817)
  weights=np.vstack([np.ones(n),1-np.eye(n),rng.multinomial(n,np.full(n,1/n),size=10000)])
  weights/=weights.sum(axis=1)[:,None]
  dx=np.diff(cuts)/si
  for tag,(loss,F) in z.items():
   base=z['two'][1]
   delta=(F-base).mean(axis=0)
   P=dx@np.maximum(delta[:-1],0);N=dx@np.maximum(-delta[:-1],0)
   hit=F[:,0].mean();gain=P-3*N+min(0,delta[0])
   assert abs((z['two'][0].mean()-loss.mean())/si-P+N)<1e-10
   t=data[data.policy==tag]
   pts.append(dict(id=task,policy=tag,groups=n,regret=loss.mean(),hit_rate=hit,expected_hits=hit*n,coverage=F[:,np.searchsorted(cuts,si/2)].mean(),hit_difference=delta[0],pos_area=P,neg_area=N,advantage=gain,Q=(t.miss_second*t.w).sum()/n,reads=(t.reads*t.w).sum()))
  pairs=[('mean','whole'),('robust','two')]+[(k,'two') for k in ['box1','box5','box10','box20']]
  for a,b in pairs:
   if b not in z:continue
   loss,F=z[a];bl,B=z[b]
   dc=F-B
   h=dc[:,0];l=loss-bl
   effects=weights@dc
   area=effects[:,:-1]*dx
   A=area.sum(axis=1)+2*np.minimum(area,0).sum(axis=1)+np.minimum(effects[:,0],0)
   for j,x in enumerate(cuts):
    areas.append(dict(id=task,A=a,B=b,cut=x,normalized=x/si,diff=effects[0,j],n=n))
   for metric,v in [('regret_difference',weights@l),('hit_difference',weights@h),('coverage_difference',effects[:,np.searchsorted(cuts,si/2)]),('advantage',A)]:
    lo,hi=np.percentile(v[1+n:],[2.5,97.5])
    ranges.append(dict(id=task,A=a,B=b,metric=metric,estimate=v[0],low=lo,high=hi,loo_min=v[1:1+n].min(),loo_max=v[1:1+n].max()))
   examples.append(dict(id=task,A=a,B=b,better=(l< -1e-10).sum(),worse=(l>1e-10).sum(),equal=(abs(l)<=1e-10).sum(),sum_wins=-np.minimum(l,0).sum(),sum_harms=np.maximum(l,0).sum(),hits_gain=h.sum(),range_min=effects[0].min(),range_max=effects[0].max()))
 save('policies',pts); save('curves',areas);save('intervals',ranges);save('exchanges',examples)
 for n,ref,scheme in [('policies','audit',['id','policy']),('intervals','intervals',['id','A','B','metric'])]:
  u=pd.read_csv(o/(n+'.csv')).set_index(scheme).sort_index()
  v=pd.read_csv(R/'checker'/(ref+'.csv')).set_index(scheme).sort_index()
  assert u.index.equals(v.index)
  d=np.abs(u[v.columns].values-v.values).max()
  print(n,len(u),'max abs diff',d)
  assert d<1e-9
if __name__=='__main__':
 with threadpool_limits(limits=1):
  lock()
  if len(sys.argv)>1 and sys.argv[1]=='offline':q=pd.read_csv(R/'results/group.csv',float_precision='round_trip')
  else:q=scores()
  output(q,Path(sys.argv[2]) if len(sys.argv)>2 else R/'results')
