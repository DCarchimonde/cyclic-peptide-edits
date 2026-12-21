"""Independent numerical check of nine fixed and reoptimized width-three limits.
Usage: python -B check_boundaries.py [directory containing Validation and Diagnostics]
This uses the forecasts and selected witnesses. No imports from the manuscript package.
A finite root is obtained by updating slope regions instead of integer bisection.
The upper check uses a separate interval integral and a budget DP on unrounded draws.
The published integer certificate remains the source of the rigorous bracket.
"""
import sys, json, csv, itertools, os
from pathlib import Path
os.environ.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
import numpy as np
from scipy.stats import norm,qmc
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path('orig')
def load(p):return json.loads((base/'Validation'/p).read_bytes())
def check(A,B,msg=''):
 if not abs(A-B)<=3e-10:raise AssertionError((A,B,msg))
def draws(d):
 result=[]
 for i,g in enumerate(d['targets']):
  n=len(g['ids']); L=np.linalg.cholesky(0.75*np.array(g['K'])+0.25*np.eye(n))
  z=qmc.Sobol(n,scramble=True,seed=741+i).random(4096)
  centers=np.array(g['mu'])/d['sigma']; noise=norm.ppf(np.clip(z,1e-14,1-1e-14))@L.T
  scores=centers+np.concatenate([noise,-noise]);reg=scores.max(axis=1,keepdims=True)-scores
  result.append(reg)
 return result
def boundary(plan,Z):
 n=len(Z); q=sum(1 not in p for p in plan)/n
 changed=[(a,p) for a,p in zip(Z,plan,strict=True) if p!=[0,1]]
 x=np.concatenate([a[:,p or [0]].min(axis=1) for a,p in changed]);y=np.concatenate([a[:,:2].min(axis=1) for a,p in changed])
 # strict changes only. compress C(t) by any point with the same count.
 cuts=np.unique(np.r_[0,3,x,y]); width=np.diff(cuts)
 c=(np.searchsorted(np.sort(x),cuts[:-1],side='right')-np.searchsorted(np.sort(y),cuts[:-1],side='right'))/(8192*n)
 ix=(cuts[:-1]<3)
 # continuous concave value as a function of contamination odds, piecewise affine.
 l=0
 for idx in range(50):
  active=c-l*q*ix
  h=int(active[0]<0); slope=1+2*(active<0)
  a=h*c[0]+np.sum(width*slope*c); b=q*(h+np.sum(width*slope*ix))
  if idx==0:nominal=a
  nextl=a/b
  if abs(nextl-l)<1e-14:break
  l=nextl
 check(a-l*b,0)
 return nominal,l/(1+l)
def upper(d,Z):
 # At the disclosed feasible dual penalty, no non-baseline list can
 # achieve an opportunity ratio above the archived upper endpoint.
 k=np.array(d['cuts_scaled'])/d['regret_scale'];s=np.array(d['slopes']);h=d['atom']; assert (k[0]==0 and np.all(np.diff(k)>0) and 0<=h<=1 and min(s)>=1 and max(s)<=3)
 def f(x):
  z=(x>0)*h+x*s[0]
  for b,t in zip(k[1:],np.diff(s)):z+=t*np.maximum(x-b,0)
  return z
 G=len(Z);dp={(0,False):0.}
 penalty=f(3.)*float(d['eps_upper'])/(1-float(d['eps_upper']))
 tested=0
 for a in Z:
  n=a.shape[1];v=f(a[:,:2].min(axis=1)).mean()
  local={(0,True):v-f(a[:,0]).mean()-penalty}
  for r in range(1,n):
   for c in itertools.combinations(range(1,n),r):
    key=(1+r,1 not in c)
    val=v-f(a[:,(0,*c)].min(axis=1)).mean()-penalty*(1 not in c)
    local[key]=max(local.get(key,-np.inf),val);tested+=1
  nxt={}
  for (b,any1),old in dp.items():
   for (size,any2),inc in local.items():
    m=(b+size,any1 or any2)
    if b+size<=2*G:nxt[m]=max(nxt.get(m,-np.inf),old+inc)
  dp=nxt
 check(dp[2*G,False],0)
 if dp[2*G,True]>1e-12:raise AssertionError(dp[2*G,True])
 return dp[2*G,True],tested
print("Panel,nominal,fixed,witness,largest_nonbaseline_total_at_upper,local_purchases")
with (base/'Diagnostics/replay/thresholds.csv').open() as f:
 for row in csv.DictReader(f):
  name=row['id']+'.json'
  proposal=load('frozen/'+name)['policies']['robust'];cert=load('frontier/certificate/'+name)
  assert len(proposal)==len(cert['mix'])==1
  Z=draws(load('inputs/'+name))
  v,fixed=boundary(proposal[0]['sets'],Z); _,witness=boundary(cert['mix'][0]['sets'],Z)
  check(v,float(row['guarantee0']))
  assert float(row['fixed_eps_lo'])<=fixed<=float(row['fixed_eps_hi'])
  assert float(row['new_policy_eps_lo'])<=witness<=float(row['new_policy_eps_hi'])
  val,total=upper(cert,Z)
  print(','.join(map(str,[row['id'],v,fixed,witness,val,total])),flush=True)
