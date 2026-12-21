"""Post-hoc exclusion, fixed plans. Arguments are the folder with results/ and output directory."""
import csv, hashlib, json,sys
from pathlib import Path
from decimal import Decimal as D, getcontext
import numpy as np
getcontext().prec=40
if not __debug__:raise RuntimeError('Enable Python assertions')
validation,out=map(Path,sys.argv[1:3])
out.mkdir(exist_ok=True,parents=True)
registry=json.loads((Path(__file__).parent/'cross_keys.json').read_text())
remove=registry['remove_new_groups_1_based']
def read(name,sha):
 p=validation/'results'/name
 assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
 with p.open(newline='',encoding='utf-8') as f:return list(csv.DictReader(f))
scores=read('group.csv','c46b0ea9c6449fce096e54bdecfead7f9e9d9ff7ec3758a2e3137de71058bb96')
orig=read('intervals.csv','8230611e8252844b8ee83d386e61bf7c3a508464a3b7312523f7568b04fa72b4')
controls={(x['id'],x['A'],x['B'],x['metric']):x for x in orig}
def arm(t,k,exclude):
 q=[r for r in scores if r['id']==t and r['policy']==k and int(r['group']) not in exclude]
 assert all(D(r['w'])==1 for r in q)
 assert len(set(r['group'] for r in q))==len(q)
 return sorted(q,key=lambda r:int(r['group']))
def evaluate(t,k,j,exclude):
 x,y=arm(t,k,exclude),arm(t,j,exclude)
 assert [(r['group'],r['n'],r['sigma']) for r in x]==[(r['group'],r['n'],r['sigma']) for r in y]
 assert len(set(r['sigma'] for r in x))==1
 G=len(x);S=D(x[0]['sigma'])
 a,b=([D(r['regret']) for r in rows] for rows in (x,y))
 # Integrate the two empirical CDFs with a monotone coupling, then check via all jump intervals.
 u,v=sorted(a),sorted(b)
 p=sum(max(D(0),r-q) for q,r in zip(u,v))/(G*S)
 n=sum(max(D(0),q-r) for q,r in zip(u,v))/(G*S)
 ha,hb=a.count(0),b.count(0)
 d=dict(regret_difference=(sum(a)-sum(b))/G,hit_difference=D(ha-hb)/G,coverage_difference=D(sum(int(z<=S/2) for z in a)-sum(int(z<=S/2) for z in b))/G,advantage=p-3*n+min(D(ha-hb)/G,D(0)))
 a,b=map(lambda v:np.array(list(map(float,v))),(a,b))
 cuts=np.unique(np.r_[0.,a,b]);sigma=float(S)
 w=np.random.default_rng(92817).multinomial(G,np.ones(G)/G,size=10_000)/G
 w=np.vstack((np.ones(G)/G,w))
 c=w@((a[:,None]<=cuts).astype(int)-(b[:,None]<=cuts).astype(int))
 vals=[w@(a-b),c[:,0],w@((a<=sigma/2).astype(int)-(b<=sigma/2).astype(int)),(np.minimum(c,3*c)[:,:-1]@np.diff(cuts))/sigma+np.minimum(0.,c[:,0])]
 z=dict(endpoint=t,A=k,B=j,removed=len(exclude),retained=G,slots=sum(int(r['n']) for r in x),retained_reads_A=sum(int(r['reads']) for r in x),retained_reads_B=sum(int(r['reads']) for r in y),mean_A=a.mean(),mean_B=b.mean(),hits_A=ha,hits_B=hb)
 for label,V in zip(d,vals):
  assert abs(float(d[label])-V[0])<1e-11
  lo,hi=np.percentile(V[1:],[2.5,97.5])
  if not exclude:
   co=controls[t,k,j,label]
   assert all(abs(float(co[h])-f)<1e-11 for h,f in [('estimate',V[0]),('low',lo),('high',hi)])
  z.update({label:V[0],label+'_lo':lo,label+'_hi':hi})
 return {k:(f'{v:.12g}' if isinstance(v,(float,np.float64)) else v) for k,v in z.items()}
rows=[]
for t in remove:
 for k,j in [('mean','whole'),('robust','two')]:
  full=evaluate(t,k,j,[])
  if remove[t]:rows.append(evaluate(t,k,j,remove[t]))
  else:rows.append(full)
assert sum(z['retained'] for z in rows if z['A']=='mean')==registry['new_after_deletions']['group_instances']
assert sum(z['slots'] for z in rows if z['A']=='mean')==registry['new_after_deletions']['slots']
with (out/'posthoc_overlap.tsv').open('w',encoding='utf-8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0],delimiter='\t',lineterminator='\n')
 w.writeheader();w.writerows(rows)
for z in rows:
 print(' '.join(str(z[k]) for k in ('endpoint','A','removed','retained','slots','retained_reads_A','retained_reads_B','hits_A','hits_B','regret_difference','advantage')))
