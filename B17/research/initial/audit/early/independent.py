from pathlib import Path
base = Path(__file__).resolve().parent
import numpy as np
import csv,itertools,math,collections
from scipy.optimize import linprog
from fractions import Fraction
from itertools import combinations

def worst(A):
 n=A.shape[1]
 out=linprog(np.ones(n), A_ub=-A, b_ub=-np.ones(A.shape[0]))
 assert out.success
 return 1/out.fun

n=0; tests=0; worst_diff=0
for k in range(2,10):
 for t in range(1,k+1):
  H=np.array([[i in h for i in range(k)] for s in range(1,k) for h in combinations(range(k),s) if len([i for i in h if i<t])<t],int)
  for m in range(2,k+1):
   P=np.array([[i in p for i in range(k)] for p in combinations(range(k),m)],int)
   dp=(1-H[:,:t])@P[:,:t].T/(1-H[:,:t]).sum(axis=1)[:,None]
   upper=worst(dp*(H@P.T>0))
   a=np.unique(P[:,:t].sum(axis=1))
   choices=[]
   if t>1: choices.append(a*(a-1)/(t*(t-1)))
   if t<k: choices.append(a*(m-a)/(t*(k-t)))
   lower=worst(np.array(choices))
   if m==2: assert abs(lower-1/(math.comb(t,2)+t*(k-t)))<1e-8
   tests+=1; n+=len(H);worst_diff=max(worst_diff,abs(upper-lower))
print('S7',tests,n,worst_diff)
rows=list(csv.DictReader(open(base/'slots.csv')))
g=collections.defaultdict(set)
for row in rows:g[row['group_id']].add(row['ly_hours'])
rows=[r for r in rows if len(g[r['group_id']])==1]
print('S5',len(rows),len({r['group_id'] for r in rows}),len({r['backbone'] for r in rows}),len({(r['source'],r['variant']) for r in rows}))
panels=evals=check=0;err=0
for team in sorted(set(r['cluster'] for r in rows)):
 G=collections.defaultdict(set)
 for r in rows:
  if r['cluster']==team:G[r['group_id']].add((r['source'],r['variant']))
 V=sorted(set.union(*G.values()))
 E=sorted({ij for g in G.values() for ij in combinations(sorted(g),2)})
 components=[]
 for g in G.values():
  for c in components[:]:
   if not g.isdisjoint(c):
    components.remove(c);g=g|c
  components.append(g)
 coeff=[1]
 for c in components:coeff=np.convolve(coeff,[1,0]+[math.comb(len(c),s) for s in range(2,len(c)+1)])
 panels+=sum(coeff[:17])
 vals=[]
 for row in csv.DictReader(open(base/'bounds.csv')):
  if row['team']!=team:continue
  cap=int(row['cap'])
  evals+=sum(coeff[:cap+1])
  P=[set(p) for p in combinations(V,min(cap,len(V)))]
  check+=len(P)
  assert len(P)==int(row['maximal_panels'])
  A=np.array([[i in p and j in p for p in P] for i,j in E],float)
  val=worst(A);vals.append(str(Fraction(val).limit_denominator()))
  err=max(err,abs(val-float(Fraction(row['exact_fraction']))))
 print(team,sorted(map(len,components)),sum(coeff[:17]),vals)
print('S8,S15',check,panels,evals,err)
