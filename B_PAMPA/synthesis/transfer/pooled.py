"""Post hoc allocation sensitivity. Does not change the locked primary schedules."""
from score import *
from scipy.stats import qmc
from scipy.special import ndtri
from itertools import product

def options(g,fp,sigma,seed):
 n=len(fp)
 gram=np.asarray([DataStructs.BulkTanimotoSimilarity(x,fp) for x in fp])
 root=np.linalg.cholesky(.75*gram+.25*np.eye(n))
 u=qmc.Sobol(n,scramble=True,seed=seed).random_base2(12)
 z=ndtri(np.clip(u,1e-14,1-1e-14))@root.T*sigma
 sims=np.array(g['mu'])+np.vstack([z,-z])
 rel=sims-sims[:,0:1]
 idx=[0,g['pair']]
 values={0:(0,[])}
 best=np.maximum(0,rel[:,idx[1]])
 while True:
  values[len(idx)]=(round(1e9*best.mean()),idx[:])
  if len(idx)==n:break
  marginal=np.maximum(0,rel-best[:,None]).mean(0)
  marginal[idx]=-np.inf
  j=int(marginal.argmax())
  idx.append(j)
  best=np.maximum(best,rel[:,j])
 return values

def dp(cases,whole=False):
 cap=len(cases)*2
 state={0:(0,())}
 for C in cases:
  nxt={}
  for k in sorted(C):
   if whole and k not in (0,max(C)):continue
   for i,(score0,prior) in state.items():
    n=i+k
    if n>cap:continue
    val=score0+C[k][0]
    if n not in nxt or val>nxt[n][0]:nxt[n]=(val,prior+(k,))
  state=nxt
 assert cap in state
 return [sorted(c[k][1]) for c,k in zip(cases,state[cap][1])]

def evaluate(g,idx,y,v):
 x=[0] if not idx else idx
 j=x[int(np.argmax(y[x]))]
 return v.max()-v[j],float(v[j]==v.max()),int(v[j]>v[0]),int(v[j]<v[0])

def run_all(cache,plans,out):
 lock=json.loads(Path('LOCK.json').read_text())
 rdkit.RDLogger.DisableLog('rdApp.*')
 archive=[];unc=[];schedules=[]
 fp=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
 for src in FILES:
  p=plans/(src+'.json')
  assert checksum(p)==lock['sources'][src]['plan']
  menus=json.loads(p.read_text())
  rows=load(src,cache)
  fps=[[fp.GetFingerprint(Chem.MolFromSmiles(rows[i]['smiles'])) for i in g['first']] for g in menus]
  sigma=lock['sources'][src]['scale']
  plans_by_seed={}
  for seed in range(4):
   cases=[options(g,b,sigma,741+seed*10000+i) for i,(g,b) in enumerate(zip(menus,fps))]
   opt=dp(cases);full=dp(cases,True)
   part=[s if len(s)==len(g['first']) else [] for g,s in zip(menus,opt)]
   pair=[sorted([0,g['pair']]) for g in menus]
   assert all(sum(len(s) for s in scheme)==2*len(menus) for scheme in [opt,full,pair])
   plans_by_seed[seed]={'hybrid':opt,'hybrid_ignore_partial':part,'whole_mc':full,'locked_pair':pair}
   for i,(g,subset,wh) in enumerate(zip(menus,opt,full)):
    schedules.append(dict(test=src,seed=seed,group=i,hybrid=' '.join(map(str,subset)),whole_mc=len(wh)))
  x,y=[[np.array([utility(src,rows[j]) for j in g[idx]]) for g in menus] for idx in ('first','second')]
  tests=[('A_P',x,y),('P_A',y,x)] if src=='brad' else [(src,x,x)]
  group_bs=draws(np.arange(len(menus)))
  scaf_bs=draws(link(menus))
  for name,r,v in tests:
   for seed,decisions in plans_by_seed.items():
    losses={}
    for label,idx in decisions.items():
     z=np.asarray([evaluate(g,i,a,b) for g,i,a,b in zip(menus,idx,r,v)])
     losses[label]=z[:,0]
     archive.append(dict(test=name,seed=seed,plan=label,reads=2*len(menus),used_reads=sum(map(len,idx)),
       complete=sum(len(i)==len(g['first']) for g,i in zip(menus,idx)),
       partial=sum(0<len(i)<len(g['first']) for g,i in zip(menus,idx)),
       loss=z[:,0].mean(),hit=z[:,1].mean(),better=z[:,2].sum(),worse=z[:,3].sum()))
    if seed==0:
     for k in ('hybrid_ignore_partial','whole_mc','locked_pair'):
      d=losses['hybrid']-losses[k]
      l,h=np.quantile(group_bs@d,[.025,.975]);a,b=np.quantile(scaf_bs@d,[.025,.975])
      unc.append(dict(test=name,minus=k,difference=d.mean(),q025=l,q975=h,linked_q025=a,linked_q975=b))
 table(out/'pooled.csv',archive);table(out/'pooled_paired.csv',unc)
 table(out/'pooled_plans.csv',schedules)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--cache',type=Path,default=Path('cache'))
 p.add_argument('--plans',type=Path,default=Path('cache/plans'))
 p.add_argument('--out',type=Path,default=Path('results'))
 a=p.parse_args()
 run_all(a.cache,a.plans,a.out)
