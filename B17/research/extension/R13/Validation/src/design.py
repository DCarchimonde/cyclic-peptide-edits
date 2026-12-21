"""Forecast-only pricing oracle and certificates. It never imports estimates of test responses."""
from pathlib import Path
from itertools import combinations
import numpy as np
from scipy.stats import qmc
from scipy.special import ndtri
from scipy.optimize import linprog
from threadpoolctl import threadpool_limits
import json,sys,hashlib
R=Path(__file__).resolve().parents[1]
BINS=np.arange(33,dtype=float)/8
def basis(r):
 # For each left boundary t compute E[(R-t)+] by suffix sums.
 z=np.sort(r);tail=np.r_[z[::-1].cumsum()[::-1],0.]
 j=np.searchsorted(z,BINS,side='right')
 v=(tail[j]-(len(z)-j)*BINS)/len(z)
 return np.r_[(r>0).mean(),v-np.r_[v[1:],0.]]
def oracle(actions,V,beta,restrict='all',budget=None):
 # Maximize additive advantage. Each state has one local best action per cost.
 G=len(actions);budget=2*G if budget is None else budget
 dp=np.full(budget+1,-np.inf);dp[0]=0.
 parents=[]
 for a,v in zip(actions,V):
  choices={}
  for i,score in enumerate(v@beta):
   c=len(a[i])
   if restrict=='whole' and c not in (0,len(a[-1])):continue
   if restrict=='pair' and c!=2:continue
   if c not in choices or score>choices[c][0]:choices[c]=(score,i)
  nxt=np.full_like(dp,-np.inf);back=np.full(budget+1,-1,dtype=int)
  for c,(score,i) in choices.items():
   if c>budget:continue
   tmp=dp[:budget+1-c]+score
   mask=tmp>nxt[c:]
   nxt[c:][mask]=tmp[mask];back[c:][mask]=i
  parents.append(back);dp=nxt
 if not np.isfinite(dp[-1]):return None,-np.inf
 state=budget;out=[]
 for a,back in zip(actions[::-1],parents[::-1]):
  i=int(back[state]);assert i>=0
  state-=len(a[i]);out.append(i)
 assert state==0
 return tuple(reversed(out)),float(dp[-1]/G)

def costs(V,A):
 return np.mean([x[j] for x,j in zip(V,A)],axis=0)
def value(v,h):return float(v[1:].sum()+2*np.minimum(v[1:],0).sum()+h*min(0,v[0]))
def column_generation(actions,V,start,h=1):
 # Dual: minimize u subject to u >= v_j . beta for every feasible schedule j.
 pool=list(dict.fromkeys(start));D=len(V[0][0]);trace=[]
 for iteration in range(150):
  H=np.array([costs(V,q) for q in pool])
  res=linprog(np.r_[np.zeros(D),1.],A_ub=np.c_[H,-np.ones(len(pool))],b_ub=np.zeros(len(pool)),bounds=[(0,h)]+[(1,3)]*(D-1)+[(None,None)],method='highs-ds',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
  assert res.success,res.message
  b=np.clip(res.x[:-1],np.r_[0,np.ones(D-1)],np.r_[h,3*np.ones(D-1)])
  p=np.maximum(0,-res.ineqlin.marginals)
  assert abs(p.sum()-1)<1e-7
  p/=p.sum()
  plan,U=oracle(actions,V,b)
  low=value(p@H,h)
  assert abs(low-res.fun)<1e-7 and U>=low-1e-8
  trace.append([low,U])
  if U-low<=1e-7 or iteration==149:break
  assert plan not in pool
  pool.append(plan)
 return [(float(r),a) for r,a in zip(p,pool) if r>0],dict(iterations=len(trace),trace=trace,upper=U,bin_lower=low,slopes=b.tolist(),atom_cap=h)
def sample(g,i,sigma):
 n=len(g['ids']);mu=np.array(g['mu'])/sigma
 L=np.linalg.cholesky(.75*np.array(g['K'])+.25*np.eye(n))
 z=ndtri(np.clip(qmc.Sobol(n,scramble=True,seed=741+i).random_base2(12),1e-14,1-1e-14))@L.T
 xy=mu+np.vstack([z,-z])
 return xy.max(axis=1)[:,None]-xy
def residual(x,a):
 return x[:,0] if not a else x[:,a].min(axis=1)
def full(actions,Rraw,mix,h):
 # Exact integration at the support of the current forecast mixture. Common penalty.
 z=[];mass=[];G=len(actions)
 for i,(a,x) in enumerate(zip(actions,Rraw)):
  local={1:-1.}
  for p,plan in mix:
   k=plan[i];local[k]=local.get(k,0)+p
  for k,w in local.items():
   if abs(w)<1e-15:continue
   r=residual(x,a[k])
   z.append(r);mass.append(np.full(len(r),w/(len(r)*G)))
 if not z:return 0.,0.,0.,0.
 z=np.concatenate(z);mass=np.concatenate(mass)
 k=np.argsort(z);z=z[k];mass=mass[k]
 # Collapse ties before accumulating, limiting cancellation drift.
 ids=np.r_[0,np.flatnonzero(np.diff(z)>0)+1]
 mass=np.add.reduceat(mass,ids);cuts=z[ids]
 delta=np.cumsum(mass,dtype=np.longdouble)
 assert abs(delta[-1])<1e-10
 hit=float(mass[0]) if cuts[0]==0 else 0.
 area=np.diff(cuts)*delta[:-1];P=float(area[area>0].sum());N=float(-area[area<0].sum())
 return P-3*N+h*min(hit,0),P,N,hit
def design(doc):
 actions=[];V=[];samples=[]
 for i,g in enumerate(doc['targets']):
  m=len(g['ids']);x=sample(g,i,doc['sigma'])
  a=[()]+[(0,)+q for c in range(1,m) for q in combinations(range(1,m),c)]
  assert a[1]==(0,1)
  z=np.array([basis(residual(x,t)) for t in a])
  actions.append(a);V.append(z[1]-z);samples.append(x)
 G=len(actions);two=(1,)*G;initial=(0,)*G
 base={'initial':initial,'two':two}
 for label,beta,restrict in [('mean',[0]+[1]*33,'all'),('pair',[0]+[1]*33,'pair'),('whole',[0]+[1]*33,'whole'),('hit',[1]+[0]*33,'all'),('fixed',[.5]+[1]*33,'all')]:
  q,v=oracle(actions,V,np.array(beta),restrict)
  if q is not None:base[label]=q
 plans={k:[(1.,q)] for k,q in base.items()}
 certs={}
 for name,h in [('robust',1),('smooth',0)]:
  mix,cert=column_generation(actions,V,[q for k,q in base.items() if k!='initial'],h)
  v=sum(p*costs(V,q) for p,q in mix)
  L,P,N,hit=full(actions,samples,mix,h)
  assert abs(P-N-v[1:].sum())<2e-8 and abs(hit-v[0])<2e-8
  corr=2*(N+np.minimum(v[1:],0).sum())
  assert abs(cert['bin_lower']-corr-L)<2e-8 and corr>=-2e-8
  cert.update(pre_fallback=L,lower=max(0.,L),certificate_gap=cert['upper']-max(0.,L),cancellation=corr,P=P,N=N,hit_change=hit,mean_gain=P-N,fallback=bool(L<0))
  plans[name]=mix if L>=0 else [(1.,two)]
  certs[name]=cert
 policies={};forecast={}
 for k,items in plans.items():
  assert abs(sum(p for p,q in items)-1)<1e-8
  policies[k]=[]
  for p,q in items:
   A=[list(a[j]) for a,j in zip(actions,q)]
   assert sum(len(z) for z in A)==(0 if k=='initial' else 2*G)
   policies[k].append(dict(weight=p,sets=A))
  d=sum(p*costs(V,q) for p,q in items)
  forecast[k]=dict(hitdiff=float(d[0]),mean_gain=float(d[1:].sum()),binned_worst=value(d,1))
 return {**{k:doc[k] for k in ['id','file','column','sign','sigma','model']},'groups':[g['ids'] for g in doc['targets']],'policies':policies,'forecast':forecast,'certificates':certs}
def main(inp,out):
 out.mkdir(exist_ok=True,parents=True)
 for path in sorted(inp.glob('*.json')):
  a=design(json.loads(path.read_text()))
  (out/path.name).write_text(json.dumps(a,sort_keys=True,allow_nan=False,separators=(',',':'))+'\n')
  print(a['id'],len(a['groups']),[(k,len(a['policies'][k]),v['iterations'],round(v['lower'],7),round(v['certificate_gap'],10)) for k,v in a['certificates'].items()],flush=True)
if __name__=='__main__':
 with threadpool_limits(limits=1):
  main(Path(sys.argv[1]) if len(sys.argv)>1 else R/'inputs',Path(sys.argv[2]) if len(sys.argv)>2 else R/'frozen')
