"""Post hoc document bootstrap with full reallocation at 2G in each replicate.
Root command: python -B checks/reopt.py. Needs no downloads. Fixed forecasts,
original Sobol draws preserved. Outputs go to checks/. See README.md for interpretation.
"""
import sys,json,csv,hashlib
from pathlib import Path
from threadpoolctl import threadpool_limits
import numpy as np
D=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(D/'src'))
import planner as p
import evaluate as e
def schedules(A,mult):
 # Repeat groups in original order. Repeated copies may be assigned different actions.
 idx=np.repeat(np.arange(len(A)),mult)
 values=[A[i] for i in idx]
 ids=p.oracle(values,'stress')
 return idx,ids
def main():
 e.verify()
 d=p.load(D/'bench/input/ExternalPapp.json')
 q=p.load(D/'bench/plans/ExternalPapp.json')
 G=len(d['targets']);s=d['sigma']
 actions=q['actions'];rows=[(i,j) for i,a in enumerate(actions) for j in range(len(a))]
 lookup={e:i for i,e in enumerate(rows)}
 samples=[p.design.sample(t,i,s) for i,t in enumerate(d['targets'])]
 ref=[t[:,:2].min(axis=1) for t in samples]
 # Lower bound the exact minimum on each bin [left,right) by
 # F_plan(left) - F_base(right-) per action. The jump term is exact.
 step=.002
 grid=np.arange(0,max(z.max() for z in ref)+2*step,step)
 J=[];low=[];prices=[];x=[];cost=[]
 for i,j in rows:
  r=actions[i][j];cost.append(r['reads']);w=r['stress_price'];prices.append(w)
  a=samples[i][:,:(r['reads'] or 1)].min(axis=1);b=ref[i];x.append(a)
  assert abs(np.mean(b-a)-r['nominal'])<1e-10
  J.append(w*(np.mean(a==0)-np.mean(b==0)))
  left=np.searchsorted(np.sort(a),grid[:-1],'right')
  right=np.searchsorted(np.sort(b),grid[1:],'left')
  low.append(w*(left-right)/len(a) if r['reads']!=2 else np.zeros(len(grid)-1))
 low=np.array(low);J=np.array(J);cost=np.array(cost)
 labs,ind=np.unique(d['blocks'],return_inverse=True)
 draws=np.random.default_rng(92817).multinomial(len(labs),np.ones(len(labs))/len(labs),10000)
 n=np.vstack([np.ones(G,dtype=int),draws[:,ind]])
 L=n.sum(axis=1)
 slots=np.zeros((len(n),len(rows)),dtype=np.int16)
 for k,h in enumerate(n):
  idx,ids=schedules(actions,h)
  if k==0:assert [actions[i][j]['reads'] for i,j in zip(idx,ids)]==list(map(len,q['plans']['new'][0]['sets']))
  for i,j in zip(idx,ids):slots[k,lookup[i,j]]+=1
  if k%2000==0:print('planned',k,flush=True)
 assert np.all(slots@cost==2*L)
 bound=np.empty(len(L))
 for i in range(0,len(L),250):
  v=slots[i:i+250].astype(float)
  c=v@low
  bound[i:i+250]=(np.minimum(0,v@J)+np.minimum(c,3*c)@np.diff(grid))/L[i:i+250]
 assert bound[0]<=q['gate']['stress']['minimum']+1e-10
 fallback=0
 for k in np.flatnonzero(bound<=1e-9+1e-11):
  ix=np.repeat(np.arange(len(rows)),slots[k])
  val=p.weighted_min(np.stack([ref[rows[t][0]] for t in ix]),np.stack([x[t] for t in ix]),np.array(prices)[ix])
  assert val>=bound[k]-1e-10
  if val<=1e-9:
   slots[k]=0
   for g,m in enumerate(n[k]):slots[k,lookup[g,1]]=m
   fallback+=1
 print('min bound',bound.min(),'direct guard checks',np.sum(bound<=1.01e-9),'fallback',fallback,flush=True)
 assert np.all(slots@cost==2*L)
 print('schedule sha256',hashlib.sha256(slots.astype('<i2').tobytes()).hexdigest())
 # Score only after every resampled list has been rebuilt and checked.
 y=e.observed(d)
 a=np.array([v.max()-v[:(c or 1)].max() for (i,j),c in zip(rows,cost) for v in [y[i]]])
 b=np.array([y[i].max()-y[i][:2].max() for i,j in rows])
 cuts=np.unique(np.r_[0,a/s,b/s])
 C=(a[:,None]/s<=cuts).astype(float)-(b[:,None]/s<=cuts).astype(float)
 ds=(slots@(a-b))/L;z=(slots@C)/L[:,None]
 least=e.least(z,np.diff(cuts))
 assert abs(least[0]-.09342213509522213)<1e-10
 with (D/'checks/reopt_draws.csv').open('w',encoding='utf-8',newline='') as f:
  out=csv.writer(f,lineterminator='\n');out.writerow(['replicate_0_is_full','groups','reads','delta_regret','delta_hit','least_gain'])
  out.writerows(zip(range(len(L)),L,L*2,ds,z[:,0],least))
 for k,v in [('groups',L),('regret',ds),('hit',z[:,0]),('least',least)]:
  print(k,v[0],np.percentile(v[1:],[2.5,50,97.5]),'positive',sum(v[1:]>0))
if __name__=='__main__':
 with threadpool_limits(limits=1):main()
