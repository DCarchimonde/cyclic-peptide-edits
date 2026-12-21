"""Independent replay of the B-line frozen decisions. Python 3.11+, numpy 2.3.5, scipy 1.17.0.
python audit.py [path/to/Validation] [destination] ; reads only derived forecast inputs,
frozen lists and published aggregate/group outcomes, no training or policy selection on test labels."""
import sys, json, csv, hashlib, math
from pathlib import Path
from itertools import combinations
from fractions import Fraction as F
import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc
here=Path(__file__).resolve().parent
root=Path(sys.argv[1]) if len(sys.argv)>1 else here.parent/'Validation'
dest=Path(sys.argv[2]) if len(sys.argv)>2 else here/'replay'
dest.mkdir(exist_ok=True,parents=True)
def read(name):
 with (root/name).open() as f:return list(csv.DictReader(f))
def dump(name,rows):
 with (dest/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def fetch(name):return json.loads((root/name).read_text())
def close(a,b):assert abs(float(a)-float(b))<3e-10,(a,b)
S=2**40;D=3;M=8192
def sim(g,i,scale):
 # Same Sobol seed and antithetic construction as the frozen finite forecast.
 n=len(g['mu'])
 u=qmc.Sobol(n,scramble=True,seed=741+i).random_base2(12)
 z=ndtri(np.clip(u,1e-14,1-1e-14))@np.linalg.cholesky(.75*np.asarray(g['K'])+.25*np.eye(n)).T
 y=np.array(g['mu'])/scale+np.vstack([z,-z])
 return np.max(y,axis=1)[:,None]-y
def fixed(r,b,count,G):
 # A single nominal list against Top two. Quantize preserving hits then integrate
 # the CDF difference minus lambda*q on [0,D). Group intervals by signed CDF count.
 def quantize(x):return np.maximum(np.floor(x*S).astype(np.int64),(x>0).astype(np.int64))
 plus,minus=map(lambda x:np.sort(quantize(x)),(r,b))
 c=np.unique(np.concatenate((plus,minus,[0,D*S])))
 edges=c[:-1];dx=np.diff(c)
 signed=np.searchsorted(plus,edges,'right')-np.searchsorted(minus,edges,'right')
 bins={}
 for k,t in zip(signed[edges<D*S].tolist(),dx[edges<D*S].tolist()):bins[k]=bins.get(k,0)+t
 assert sum(bins.values())==S*D
 tail=sum(min(k,3*k)*t for k,t in zip(signed[edges>=D*S].tolist(),dx[edges>=D*S].tolist()))
 def val(a,n):
  h=min(0,n*int(signed[0])-a*count*M)*S
  return h+tail*n+sum(min(d,3*d)*t for k,t in bins.items() for d in [k*n-a*count*M])
 # |loss error| <=6/S. Seek strict sign margins using integer arithmetic.
 N=10**12;tol=6*G*M*N;lo=0;hi=N
 assert val(0,N)>tol and val(N,N)<-tol and count>0
 while hi-lo>1:
  mid=(lo+hi)//2
  if val(mid,N)>0:lo=mid
  else:hi=mid
 pad=math.ceil(6*G*N/(S*D*count))+1
 lo-=pad;hi+=pad
 assert val(lo,N)>tol and val(hi,N)<-tol
 return val(0,1)/(G*M*S),float(F(lo,N+lo)),float(F(hi,N+hi))
ds=read('frontier/certificate/critical.csv')
raw=read('results/group.csv')
obs={(row['id'],row['policy']):row for row in read('results/policies.csv')}
order='Papp Efflux KSOL HLM MLM BioSOL BioHLM BioER Papp_ET'.split()
fore=[];stats=[];qp=[];papp=[]
for key in order:
 d=fetch('frozen/'+key+'.json');u=fetch('inputs/'+key+'.json');sig=d['sigma'];close(sig,u['sigma'])
 assert all(len(d['policies'][m])==1 and abs(d['policies'][m][0]['weight']-1)<1e-10 for m in ('mean','whole','two','robust','hit'))
 p={k:v[0]['sets'] for k,v in d['policies'].items()}
 G=len(p['robust'])
 assert [g['ids'] for g in u['targets']]==d['groups']
 # qPO test: unique simulated optimum. The predicted leader is retained even on skip.
 dp={0:0};draws=0;tested=0;ties=0;exact=0;A=[];B=[]
 for i,g in enumerate(u['targets']):
  x=sim(g,i,sig);n=x.shape[1];cnt=(x==0).sum(axis=0);ties+=int(np.sum((x==0).sum(axis=1)!=1))
  assert n>=3 and ties==0 and p['two'][i]==[0,1]
  opts={0:int(cnt[0])}
  for c in range(2,n+1):
   opts[c]=int(cnt[0]+sum(sorted(cnt[1:],reverse=True)[:c-1]))
   for t in combinations(range(1,n),c-1):
    idx=[0,*t];score=int((x[:,idx].min(axis=1)==0).sum())
    assert score==sum(cnt[idx]) and score<=opts[c]
    tested+=1
  nxt={}
  for k,v in dp.items():
   for cost,reward in opts.items():
    if k+cost<=2*G:nxt[k+cost]=max(nxt.get(k+cost,-1),v+reward)
  dp=nxt
  exact+=int(cnt[p['hit'][i] or [0]].sum());draws+=M
  A.append(np.min(x[:,p['robust'][i] or [0]],axis=1));B.append(np.min(x[:,:2],axis=1))
 assert exact==dp[2*G]
 close(exact/draws-np.mean(np.concatenate(B)==0),d['forecast']['hit']['hitdiff'])
 qp.append(dict(id=key,groups=G,group_draws=draws,tied_draws=ties,purchased_subsets=tested,optimal_hit_count=dp[2*G],archived_hit_count=exact))
 omitted=sum(1 not in a for a in p['robust'])
 v,lo,hi=fixed(np.concatenate(A),np.concatenate(B),omitted,G)
 close(v,d['certificates']['robust']['lower'])
 cert=next(row for row in ds if row['id']==key)
 assert hi<float(cert['eps_lower'])
 fore.append(dict(id=key,G=G,omitted=omitted,q=omitted/G,same_as_flexible=int(p['mean']==p['robust']),guarantee0=v,fixed_eps_lo=f'{lo:.13f}',fixed_eps_hi=f'{hi:.13f}',new_policy_eps_lo=cert['eps_lower'],new_policy_eps_hi=cert['eps_upper'],reported_least_gain=obs[key,'robust']['advantage']))
 xout=dict(id=key,G=G,sigma=sig); paired={}
 for m in ('whole','mean','two','hit','robust'):
  r=sorted([z for z in raw if z['id']==key and z['policy']==m],key=lambda z:int(z['group']))
  assert len(r)==G and sum(len(a) for a in p[m])==2*G
  assert all(float(a['w'])==1 and int(a['group'])==i+1 and len(p[m][i])==int(a['reads']) for i,a in enumerate(r))
  a=np.array([float(z['regret']) for z in r]);paired[m]=a
  xout[m+'_L']=a.mean();xout[m+'_hits']=int((a==0).sum())
  close(a.mean(),obs[key,m]['regret']);close((a==0).sum(),obs[key,m]['expected_hits'])
 a,b=paired['mean'],paired['whole'];w=(b-a).clip(0).mean();h=(a-b).clip(0).mean();wass=np.mean(abs(np.sort(a)-np.sort(b)))
 j=(w+h-wass)/2; gain=float(np.mean(b-a));hit_delta=int((a==0).sum()-(b==0).sum())
 threshold=-gain*G/hit_delta if gain*hit_delta<0 else None
 xout.update(regret_difference=-gain,hit_difference=hit_delta,h_cross_raw=threshold,h_cross_calibrated=None if threshold is None else threshold/sig,W=w,H=h,J=j,P=w-j,N=h-j)
 stats.append(xout)
 if key=='Papp':
  for i,(x,y) in enumerate(zip(a,b)):
   papp.append(dict(group=i+1,whole_regret=y,flexible_regret=x,whole_reads=len(p['whole'][i]),flexible_reads=len(p['mean'][i]),gain=y-x,who_hits=('both' if y==0 else 'Flexible') if x==0 else ('Whole' if y==0 else 'neither')))
  assert sum(z['who_hits']=='neither' and z['gain']>0 for z in papp)==6
  print('Papp',sum(z['gain'] for z in papp if z['who_hits']=='neither'),sum(z['gain'] for z in papp))
 print(key,omitted,round(v,6),'fixed',round(lo*100,5),'reopt',round(float(cert['eps_lower'])*100,5),threshold and (threshold,threshold/sig))
assert sum(r['same_as_flexible'] for r in fore)==8
dump('thresholds.csv',fore);dump('observed.csv',stats);dump('qpo_check.csv',qp);dump('Papp_pairs.csv',papp)
print('qPO group draws, nonempty subsets',sum(t['group_draws'] for t in qp),sum(t['purchased_subsets'] for t in qp))
