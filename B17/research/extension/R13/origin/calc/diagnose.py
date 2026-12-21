"""Post hoc allocation accounting, read-only with respect to the frozen inputs.
python diagnose.py PATH_TO_Validation. No fitting or selection of policies.
Each row corresponds to an endpoint and scaffold. All values in native transformed
score units except for the least gains (dimensionless). Tied maxima count as hits.
"""
import csv,json,sys
from pathlib import Path
import numpy as np
from scipy.stats import qmc, binomtest
from scipy.special import ndtri
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('Validation')
out=Path(__file__).resolve().parent
def read(fn):
 with (root/f'results/{fn}.csv').open(encoding='utf8') as f:return list(csv.DictReader(f))
def save(fn,records):
 with (out/(fn+'.csv')).open('w',newline='',encoding='utf-8-sig') as f:
  w=csv.DictWriter(f,list(records[0]));w.writeheader();w.writerows(records)
def score(A,B):
 # worst common penalty gain for A vs B, for equally weighted, calibrated regrets
 A,B=np.sort(np.ravel(A)),np.sort(np.ravel(B))
 A,B=np.maximum(0,A),np.maximum(0,B)
 x=np.unique(np.r_[0,A,B])
 c=(np.searchsorted(A,x,side='right')-np.searchsorted(B,x,side='right'))/len(A)
 return min(0,c[0])+(np.diff(x)*np.minimum(c[:-1],3*c[:-1])).sum()
data=read('group')
gains={(r['id'],r['policy']):float(r['advantage']) for r in read('policies')}
rows=[];totals=[]
for task in 'Papp Efflux KSOL HLM MLM BioSOL BioHLM BioER Papp_ET'.split():
 inp=json.loads((root/f'inputs/{task}.json').read_text())
 d=json.loads((root/f'frozen/{task}.json').read_text())
 sigma=d['sigma'];G=len(d['groups'])
 def sets(m):
  assert len(d['policies'][m])==1
  return d['policies'][m][0]['sets']
 R=sets('robust');T=sets('two')
 assert sum(map(len,R))==sum(map(len,T))==2*G
 assert all(g==[0,1] for g in T)
 def losses(m):
  gr={int(r['group']):float(r['regret']) for r in data if r['id']==task and r['policy']==m}
  return np.array([gr[j+1] for j in range(G)])
 a=losses('robust');b=losses('two')
 fA=[];fB=[];kind=[]
 for j,(g,s) in enumerate(zip(inp['targets'],R)):
  assert g['ids']==d['groups'][j] and (not s or 0 in s)
  k=len(g['mu'])
  u=qmc.Sobol(k,scramble=True,seed=741+j).random_base2(12)
  z=ndtri(np.clip(u,1e-14,1-1e-14))@np.linalg.cholesky(.75*np.asarray(g['K'])+.25*np.eye(k)).T
  y=np.array(g['mu'])/sigma+np.vstack([z,-z])
  best=y.max(axis=1)
  fA.append(best-y[:,s or [0]].max(axis=1))
  fB.append(best-y[:,:2].max(axis=1))
  kind.append('skip' if not s else 'omit_second' if 1 not in s else 'expand_pair' if len(s)>2 else 'keep_pair')
 fA,fB=np.array(fA),np.array(fB)
 fg=(fB-fA).mean(axis=1)*sigma;obs=b-a
 fq=score(fA,fB);oq=score(a/sigma,b/sigma)
 assert abs(fq-d['certificates']['robust']['lower'])<1e-8
 assert abs(oq-gains[task,'robust'])<1e-9
 omit=np.array([1 not in s for s in R])
 assert np.all(obs[~omit]>=-1e-9)
 keep=np.arange(G)
 for j,s in enumerate(R):
  rows.append(dict(endpoint=task,group=j+1,rank_list=' '.join(str(i+1) for i in s) or 'skip',action=kind[j],runner_up_omitted=int(omit[j]),delta_reads=len(s)-2,sim_gain=fg[j],observed_gain=obs[j],robust_regret=a[j],top_two_regret=b[j],loo_least_gain=score(a[keep!=j]/sigma,b[keep!=j]/sigma)))
 z=dict(endpoint=task,groups=G,omissions=omit.sum(),expanded=kind.count('expand_pair'),omission_forecast_net_cost=-fg[omit].sum(),omission_recorded_net_cost=-obs[omit].sum(),expansion_forecast_net_gain=fg[~omit].sum(),expansion_recorded_net_gain=obs[~omit].sum(),sim_least=fq,observed_least=oq)
 totals.append(z);print(*[round(v,5) if type(v) not in (str,int) else v for v in z.values()])
 if task=='Papp':
  assert R==sets('mean')
  w=losses('whole')
  ef=((a==0)&(w!=0)).sum(); ew=((a!=0)&(w==0)).sum()
  print('flex only, whole only, discordant pairs p',ef,ew,binomtest(ef,ef+ew).pvalue)
  print('actions',[(r,sum(np.array(kind)==r),sum(obs[np.array(kind)==r]),sum(fg[np.array(kind)==r])) for r in sorted(set(kind))])
  print('loo crossings',[(r['group'],r['loo_least_gain']) for r in rows if r['loo_least_gain']>0])
  print('losses / gains / ties in omissions',sum(obs[omit]<0),sum(obs[omit]>0),sum(obs[omit]==0))
save('actions',rows);save('summary',totals)
