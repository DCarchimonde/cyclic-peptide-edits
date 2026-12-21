"""Independent allocation audit on the three ChEMBL rosters.

Uses only this audit's replay.py helpers and NumPy/SciPy. The OOF records and
mean vectors are frozen input. It regenerates prices, Gaussian draws,
nominal action values, scan-order exact budget solutions and empirical gains.
The optimization uses the saved action floats after comparison, since a
last-bit change can select a different exact maximizer. A coarser CDF grid
independently certifies every tested guard without early termination.
"""
from replay import options, panel_sources, load, read, write, observed, interval, resample, close
import hashlib
import numpy as np
from scipy.stats import qmc
from scipy.special import ndtri

def price(calib,x,skip):
 def take(d,key):
  values=d[key][:1] if skip else d[key][1:]
  return np.asarray(values)
 U=[take(d,'x') for d in calib];Y=[take(d,'y') for d in calib]
 mu=np.array([arr.mean() for arr in U]);N=len(mu)
 k=[1/(1+np.log((arr+.01)/(x+.01))**2) for arr in U]
 def weighted(z):return np.array([np.mean(a*b) for a,b in zip(k,z)])
 wa,wb=weighted(Y),weighted(U)
 numerator=wa.sum()+8*mu.mean();denominator=wb.sum()+8*mu.mean()
 z=8*(mu.sum()-mu)/(N-1)
 leave=(wa.sum()-wa+z)/(wb.sum()-wb+z)
 se=leave.std()*np.sqrt(N-1)
 return numerator/denominator,se

def simulate(doc,actions,training):
 ys=[]
 for i,(g,pricing) in enumerate(zip(doc['targets'],actions)):
  n=len(g['ids'])
  base=qmc.Sobol(d=n,scramble=True,seed=741+i).random_base2(12)
  unit=ndtri(np.clip(base,1e-14,1-1e-14))
  errors=unit@np.linalg.cholesky(.75*np.array(g['K'])+.25*np.eye(n)).T
  y=np.vstack([errors,-errors])+np.array(g['mu'])[None,:]/doc['sigma']
  maxima=np.maximum.accumulate(y,axis=1)
  # Column 0 is skip, column 1 pays the first two, column 2 the first three, etc.
  yloss=maxima[:,-1,None]-maxima
  gains=(maxima-maxima[:,1,None]).mean(axis=0)
  for j,r in enumerate(pricing):
   close(gains[j],r['nominal'])
   p,se=price(training,abs(gains[j]),j==0) if j!=1 else (1.,0.)
   sp=max(p+(se if j==0 else -se),0)
   close([p,se,sp,sp*gains[j]],[r[a] for a in ('point_price','se','stress_price','stress')])
  ys.append(yloss.T)
 return ys

def solve(count,values):
 # Fill an independent dynamic table for each roster in this batch, processing
 # all copies of a given group consecutively. Exact ties keep smaller purchases.
 n,G=count.shape
 sizes=count.sum(axis=1);cap=int(2*max(sizes))
 mapping=np.full((n,int(max(sizes))),G,dtype=int)
 for j,row in enumerate(count):mapping[j,:sizes[j]]=np.repeat(np.arange(G),row)
 m=max(map(len,values))
 cost=np.array([0,*range(2,m+1)])
 jx=np.full((G+1,m),-np.inf);jx[-1,0]=0
 for i,row in enumerate(values):jx[i,:len(row)]=row
 prior=np.full((n,cap+1),-np.inf);prior[:,0]=0.
 sequence=[]
 for idx in mapping.T:
  choices=jx[idx]
  after=prior+choices[:,[0]]
  act=np.zeros(after.shape,dtype=np.uint8)
  for j in range(1,m):
   k=cost[j];target=after[:,k:]
   candidate=prior[:,:-k]+choices[:,j,None]
   use=candidate>target
   np.copyto(act[:,k:],j,where=use)
   np.maximum(target,candidate,out=target)
  prior=after;sequence.append(act)
 trace=np.arange(n);budget=2*sizes
 value=prior[trace,budget];assert np.all(np.isfinite(value))
 offsets=np.r_[0,np.cumsum(list(map(len,values)))]
 selected=np.zeros((n,offsets[-1]+1),dtype=np.int16)
 for idx,step in zip(mapping.T[::-1],sequence[::-1]):
  j=step[trace,budget]
  selected[trace,offsets[idx]+j]+=1
  budget-=cost[j]
 assert not np.any(budget)
 close(selected[:,:-1]@np.concatenate(values),value)
 return selected[:,:-1]

def guard(ys,pr,out):
 # Integrating each interval's worst endpoints gives a simultaneous lower
 # bound even if the difference changes sign between consecutive endpoints.
 # The interval width is doubled relative to the reference implementation.
 delta=.004
 grid=np.arange(0,max(x.max() for x in ys)+2*delta,delta)
 low=np.zeros((len(pr),len(grid)-1));hit=np.zeros(len(pr))
 i=0
 for losses in ys:
  base=losses[1]
  right=np.searchsorted(np.sort(base),grid[1:],'left')
  for j,loss in enumerate(losses):
   if j!=1:
    left=np.searchsorted(np.sort(loss),grid[:-1],'right')
    low[i,:]=(left-right)/len(loss)
    hit[i]=np.mean(loss==0)-np.mean(base==0)
   i+=1
 mins=[]
 for off in range(0,len(out),500):
  w=out[off:off+500]*pr
  c=w@low
  b=np.minimum(c,3*c)@np.diff(grid)+np.minimum(0,w@hit)
  mins.append((b/out[off:off+500].sum(axis=1)).min())
 return min(mins)

def main():
 arg=options();root=arg.base
 training=load(root/'R13/bench/development/Papp.json')
 rows=[]
 for k,folder,d,p in panel_sources(root):
  if k not in ('ExternalPapp','PappExtra','PappStrict'):continue
  g=len(d['targets']);levels=p['actions']
  ys=simulate(d,levels,training)
  directory=root/'E17/m14'
  if k!='ExternalPapp':directory/='extra'
  if k=='PappStrict':directory/='strict'
  checks=read(directory/'guard_checks.csv')
  count=np.vstack([np.ones(g,int),resample(d['blocks'])])
  sizes=count.sum(axis=1)
  steps=np.array([r['reads'] for level in levels for r in level])
  owner=np.repeat(np.arange(g),list(map(len,levels)))
  plans={'two':count[:,owner]*(steps==2)}
  for name,col in [('guard','nominal'),('new','stress')]:
   obj=[np.array([r[col] for r in level]) for level in levels]
   occ=np.concatenate([solve(count[x:x+200],obj) for x in range(0,len(count),200)])
   assert np.array_equal(occ@steps,2*sizes)
   assert np.allclose(np.add.reduceat(occ,np.where(steps==0)[0],axis=1),count)
   assert list(steps[occ[0]==1])==list(map(len,p['plans'][name][0]['sets']))
   pr=np.array([r['stress_price'] if name=='new' else 1 for level in levels for r in level])
   bound=guard(ys,pr,occ)
   assert bound>1e-9
   calculated=hashlib.sha256(occ.astype('<i2').tobytes()).hexdigest()
   c=next(c for c in checks if c.get('guarded',c.get('policy'))==name and c['panel']==d['id'])
   assert int(c['fallbacks'])==0 and calculated==c.get('guarded_schedule_sha256',c.get('schedule_sha256'))
   print(k,name,'independent lower bound',bound,'digest',calculated,flush=True)
   plans[name]=occ
  raw=observed(root,k,d)
  loss=np.concatenate([x.max()-np.maximum.accumulate(x) for x in raw])
  support,idx=np.unique(loss,return_inverse=True)
  width=np.diff(support)/d['sigma']
  for other in ['two','guard']:
   delta=plans['new']-plans[other]
   sorted_order=idx.argsort()
   hist=np.add.reduceat(delta[:,sorted_order],np.cumsum(np.r_[0,np.bincount(idx)])[:-1],axis=1)
   h=hist[:,0]/sizes
   curve=hist.cumsum(axis=1)[:,:-1]
   M=np.minimum(curve,3*curve)@width/sizes+np.minimum(h,0)
   accum=np.column_stack((delta@loss/sizes,h,M))
   z=interval(k,'new',other,'document_replanned',accum[0],accum[1:])
   if k=='ExternalPapp':
    ref=read(directory/'fixed_vs_replanned.csv');lo,hi='replanned_low','replanned_high'
   else:
    ref=[r for r in read(directory/'intervals.csv') if r['method']=='replanned'];lo,hi='low','high'
   for j,q in [('delta_regret','dR'),('delta_hit','dH'),('least_gain','M')]:
    r=next(t for t in ref if t['A']=='new' and t['B']==other and t['metric']==j)
    close([z[q],z[q+'_lower'],z[q+'_upper']],[r['estimate'],r[lo],r[hi]])
   rows.append(z)
 write(arg.out/'replanned.csv',rows)
 print('PASS all six paired comparisons against the original bootstrap outputs.')
if __name__=='__main__':main()
