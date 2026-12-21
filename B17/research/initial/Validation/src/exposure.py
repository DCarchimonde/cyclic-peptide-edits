"""Secondary plans with a bounded contamination component. No source data access."""
from design import *
def makevalues(doc):
 V=[];actions=[];samples=[];exposure=[]
 for i,g in enumerate(doc['targets']):
  x=sample(g,i,doc['sigma']);m=x.shape[1];samples.append(x)
  a=[()]+[(0,)+q for c in range(1,m) for q in combinations(range(1,m),c)]
  actions.append(a)
  z=np.array([basis(residual(x,t)) for t in a]);V.append(z[1]-z)
  exposure.append(np.array([float(1 not in s) for s in a]))
 return actions,samples,V,exposure
def underbox(a,samples,mix,eps,D=3):
 # Build full continuous support. Q has b-challenger only high; F_new−F_top2 then −omission on [0,D).
 z=[];w=[];G=len(a);Q=0.
 for i,(acts,x) in enumerate(zip(a,samples)):
  local={1:-1.}
  for p,plan in mix:
   k=plan[i];local[k]=local.get(k,0)+p
   if 1 not in acts[k]:Q+=p/G
  for k,mass in local.items():
   if abs(mass)<1e-15:continue
   r=residual(x,acts[k]);z.append(r);w.append(np.full(len(r),(1-eps)*mass/len(r)/G))
 z=np.concatenate(z+[np.array([0.,D])]);w=np.concatenate(w+[np.array([-eps*Q,eps*Q])])
 I=z.argsort();z=z[I];w=w[I];J=np.r_[0,np.flatnonzero(np.diff(z)>0)+1]
 F=np.cumsum(np.add.reduceat(w,J),dtype=np.longdouble);assert abs(F[-1])<1e-9
 delta=F[:-1]*np.diff(z[J])
 P=float(delta[delta>0].sum());N=float(-delta[delta<0].sum())
 return P-3*N+min(float(F[0]),0),P,N,float(F[0]),Q

def boxplan(doc,master):
 actions,x,V,q=makevalues(doc)
 G=len(actions);two=(1,)*G
 initial=[tuple(acts.index(tuple(a)) for acts,a in zip(actions,master['policies'][k][0]['sets'])) for k in ('two','mean','whole','fixed','hit','pair') if k in master['policies']]
 d=basis(np.array([3.]))
 policies={};certs={}
 for pct in [1,5,10,20]:
  eps=pct/100.
  H=[(1-eps)*v-eps*r[:,None]*d for r,v in zip(q,V)]
  mix,c=column_generation(actions,H,initial)
  L,P,N,hit,Q=underbox(actions,x,mix,eps)
  v=sum(p*costs(H,r) for p,r in mix)
  assert abs(P-N-v[1:].sum())<5e-8 and abs(hit-v[0])<5e-8
  assert -1e-8<L-c['bin_lower']+2*(N+np.minimum(v[1:],0).sum())<1e-8
  if L<0:mix=[(1.,two)]
  c.update(lower=max(L,0.),pre_fallback=L,Q_before_fallback=Q,fallback=bool(L<0),Q=0 if L<0 else Q,certificate_gap=c['upper']-max(L,0.))
  k='box'+str(pct)
  policies[k]=[dict(weight=p,sets=[list(t[j]) for t,j in zip(actions,r)]) for p,r in mix]
  certs[k]=c
 return {**{k:master[k] for k in ['id','file','column','sign','sigma','model','groups']},'policies':policies,'certificates':certs}
if __name__=='__main__':
 with threadpool_limits(limits=1):
  dest=Path(sys.argv[1]) if len(sys.argv)>1 else R/'extra'
  dest.mkdir(exist_ok=True,parents=True)
  for f in sorted((R/'inputs').glob('*.json')):
   b=boxplan(json.loads(f.read_text()),json.loads((R/'frozen'/f.name).read_text()))
   (dest/f.name).write_text(json.dumps(b,sort_keys=True,allow_nan=False,separators=(',',':'))+'\n')
   print(b['id'],[(k,len(b['policies'][k]),round(v['Q'],4),round(v['lower'],7),round(v['certificate_gap'],8)) for k,v in b['certificates'].items()],flush=True)
