"""One-shot acquisition criteria on R13 forecast draws. Does not import scoring code.
Reuses only the frozen forecasts and design routine. No fitted constants depend on the observed panel."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'common'))
from paths import *
from itertools import combinations
import design
from scipy.special import log_ndtr,ndtri
from scipy.stats import qmc
from threadpoolctl import threadpool_limits
from independent13 import optimal
OUT=E/'m17'
names=['qPO','best','qKG','GIBBON','VTL','qEI','logdet']
def group(t,i,sigma):
 n=len(t['ids']); mu=np.array(t['mu'])/sigma
 S=.75*np.asarray(t['K'])+.25*np.eye(n)
 assert np.allclose(np.diag(S),1) and mu[0]==mu.max()
 U=qmc.Sobol(n,scramble=True,seed=741+i).random_base2(12)
 v=ndtri(np.clip(U,1e-14,1-1e-14))@np.linalg.cholesky(S).T
 centered=np.vstack((v,-v))
 y=mu+centered
 peak=y.max(axis=1)
 winners=(y==peak[:,None])
 gamma=peak[:,None]-mu
 inv=np.exp(-.5*gamma**2-.5*np.log(2*np.pi)-log_ndtr(gamma))
 variance=1-inv*(gamma+inv)
 assert variance.min()>0
 single=-.5*np.log(variance).mean(axis=0)
 sets=[()]+[(0,)+c for k in range(1,n) for c in combinations(range(1,n),k)]
 values=[[winners[:,0].mean(),0.,0.,0.,0.,0.,0.]]
 for c in sets[1:]:
  idx=list(c);sel=y[:,idx]
  Y=sel.max(axis=1)
  inc=Y-mu[0];H=S[np.ix_(idx,idx)];gain=np.linalg.solve(H,S[idx,:])
  post=mu+centered[:,idx]@gain
  # Noiseless Gaussian conditioning. Measured entries in the posterior mean equal realized scores.
  assert np.max(np.abs(post[:4,idx]-sel[:4]))<1e-10
  recovered=S[:,idx]@gain
  qkg=post.max(axis=1).mean()-mu[0]
  gibbon=.5*np.linalg.slogdet(H)[1]+single[idx].sum()
  # Average variance removed from all n(n-1)/2 unordered score differences.
  vtl=(n*np.trace(recovered)-recovered.sum())/(n*(n-1)/2)
  det=.5*np.linalg.slogdet(H+np.eye(len(c)))[1]
  values.append([(Y==peak).mean(),inc.mean(),qkg,gibbon,vtl,np.maximum(inc,0).mean(),det])
  assert abs(qkg-inc.mean()-np.maximum(0,post.max(axis=1)-Y).mean())<1e-9 and vtl>=-1e-10
  if len(c)==n:assert abs(qkg-inc.mean())<1e-10 and np.isclose(values[-1][0],1.)
 vals=np.array(values)
 assert np.all(np.isfinite(vals)) and np.all(vals[:,5]>=vals[:,1]-1e-10)
 return sets,vals

def make(d):
 G=len(d['targets']);a=[];v=[]
 for i,t in enumerate(d['targets']):
  ai,vi=group(t,i,d['sigma']);a.append(ai);v.append(vi)
 plans={};obj={};bounds=[]
 for j,name in enumerate(names):
  for prefix in [False,True]:
   lab=name+('_prefix' if prefix else '')
   ix=[[k for k,c in enumerate(s) if not prefix or list(c)==list(range(len(c)))] for s in a]
   acts=[[ag[k] for k in jj] for ag,jj in zip(a,ix)]
   vals=[z[jj,j:j+1] for z,jj in zip(v,ix)]
   ids,opt=design.oracle(acts,vals,np.ones(1))
   sets=[list(s[k]) for s,k in zip(acts,ids)]
   assert sum(map(len,sets))==2*G
   # independent DP on the best of each cost
   curves=[]
   for sg,score in zip(acts,vals):
    best={}
    for c,y in zip(sg,score):best[len(c)]=max(best.get(len(c),-np.inf),float(y[0]))
    curves.append(list(best.items()))
   assert abs(optimal(curves,2*G)[0]/G-opt)<1e-8
   if prefix:assert opt<=obj[name]+1e-8
   obj[lab]=float(opt);plans[lab]=[dict(weight=1.,sets=sets)]
 return dict(id=d['id'],plans=plans,groups=[t['ids'] for t in d['targets']],objective=obj)
def main():
 summary=[]
 for b,key,d in all_input():
  if len(sys.argv)>1 and key not in sys.argv[1:]:continue
  s=make(d);dump(OUT/'plans'/(key+'.json'),s)
  ref=load(b/'plans'/(key+'.json'))['plans']
  def mismatch(n,k):
   return sum(aa!=bb for aa,bb in zip(s['plans'][n][0]['sets'],ref[k][0]['sets']))
  rec=dict(panel=key,groups=len(d['targets']),qPO_vs_Hit=mismatch('qPO','hit'),best_vs_mean=mismatch('best','mean'),best_prefix_vs_prefix=mismatch('best_prefix','prefix'))
  print(rec,flush=True);summary.append(rec)
 if len(sys.argv)==1:write(OUT/'identity.csv',summary)
if __name__=='__main__':
 with threadpool_limits(limits=1):main()
