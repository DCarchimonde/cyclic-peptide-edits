"""Matched two-read transfer using hash-pinned, already allocated panels."""
from plan import *
def table(file,data):
 with file.open('w',encoding='utf8',newline='') as f:
  ww=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
  ww.writeheader()
  for r in data:ww.writerow({k:format(v,'.11g') if isinstance(v,(float,np.floating)) else v for k,v in r.items()})
def link(menus):
 labels=list(range(len(menus))); seen={}
 for i,g in enumerate(menus):
  for t in g['tags']:
   j=seen.setdefault(t,i)
   ri,rj=labels[i],labels[j]
   labels=[rj if k==ri else k for k in labels]
 return np.unique(labels,return_inverse=True)[1]
def alternatives(g,y,policy,gate):
 if policy=='uniform':return 0,list(range(len(y)))
 if policy=='prior':return 0,[0]
 if policy.startswith('whole'):
  if not g[policy]:return 0,[0]
  return len(y),[int(y.argmax())]
 idx={'two':[1],'pair':[g['pair']],'distant':[g['distant']],'random':range(1,len(y))}[policy]
 # The decision uses only y[0] and y[j] in each two-product draw.
 return 2,[j if y[j]-y[0]>gate else 0 for j in idx]

def score(menus,read,actual,pol,threshold):
 records=[]
 for g,y,v in zip(menus,read,actual):
  paid,j=alternatives(g,y,pol,threshold)
  gain=v[j]-v[0]
  records.append([paid,np.mean(v.max()-v[j]),np.mean(v[j]==v.max()),np.mean(np.array(j)!=0),
    np.mean(gain>0),np.mean(gain<0),np.mean(gain)])
 return np.array(records)
def draws(groups):
 rng=np.random.default_rng(741)
 n=max(groups)+1
 w=rng.multinomial(n,np.full(n,1/n),size=10000)[:,groups]
 return w/w.sum(axis=1,keepdims=True)
def run(cache,plans,out):
 lock=json.loads(Path('LOCK.json').read_text())
 assert checksum(Path('PROTOCOL.md'))==lock['protocol']
 assert checksum(Path('plan.py'))==lock['code']
 for src in FILES:
  if checksum(plans/(src+'.json'))!=lock['sources'][src]['plan']:
   raise ValueError('Plan changed. Use the locked plan files for replay.')
 out.mkdir(exist_ok=True,parents=True)
 summary=[]; diffs=[]; details=[];meta={}
 for src in FILES:
  menus=json.loads((plans/(src+'.json')).read_text())
  rows=load(src,cache)
  x,y=[[np.array([utility(src,rows[j]) for j in g[idx]]) for g in menus] for idx in ('first','second')]
  a=link(menus);m=len(menus)
  boot1=draws(np.arange(m))
  boot2=draws(a)
  meta[src]=dict(components=len(set(a)),largest=max(Counter(a.tolist()).values()))
  if src=='brad':
   delta=abs(np.concatenate(x)-np.concatenate(y))
   meta[src].update(matched_records=len(delta),identical=int((delta==0).sum()),
      median_abs=float(np.median(delta)),p95=float(np.quantile(delta,.95)),max_abs=float(delta.max()),
      nonidentical_groups=sum(not np.array_equal(i,j) for i,j in zip(x,y)))
   pairs=[('A_P',x,y),('P_A',y,x),('A_A',x,x),('P_P',y,y)]
  else:pairs=[(src,x,x)]
  for name,r,v in pairs:
   panel={}
   for policy in ('prior','uniform','pair','two','random','distant','whole_value','whole_count'):
    for gate in ([0,5,10,25] if src=='brad' and policy in ('pair','two','random','distant') else [0]):
     label=policy+('_'+str(gate) if gate else '')
     arr=score(menus,r,v,policy,gate)
     panel[label]=arr[:,1]
     paid=int(arr[:,0].sum())
     if policy not in ('uniform','prior'): assert paid==2*m
     if r is v and policy!='uniform':assert arr[:,5].sum()==0
     summary.append(dict(test=name,policy=label,menus=m,reads=paid,loss=arr[:,1].mean(),hit=arr[:,2].mean(),
       switched=arr[:,3].sum(),better=arr[:,4].sum(),worse=arr[:,5].sum(),mean_gain=arr[:,6].mean()))
     if policy=='pair' and gate==0:
      for i,z in enumerate(arr):
       details.append(dict(test=name,menu=i,component=a[i],size=len(r[i]),leaders=menus[i]['first'][0],
         partner=menus[i]['first'][menus[i]['pair']],switched=int(z[3]),gain=z[6],paired_loss=z[1],prior_loss=panel['prior'][i]))
   for main in panel:
    others=[label for label in panel if label!=main] if main=='pair' else ['prior',main.split('_')[0]] if main[-1].isdigit() else []
    for other in others:
     z=panel[main]-panel[other]
     lo,hi=np.quantile(boot1@z,[.025,.975]); slo,shi=np.quantile(boot2@z,[.025,.975])
     loo=(z.sum()-z)/(len(z)-1)
     diffs.append(dict(test=name,first=main,second=other,delta=z.mean(),q025=lo,q975=hi,
       linked_q025=slo,linked_q975=shi,loo_min=loo.min(),loo_max=loo.max()))
 table(out/'summary.csv',summary);table(out/'paired.csv',diffs)
 table(out/'changes.csv',details);save(out/'checks.json',meta)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--cache',type=Path,default=Path('cache'))
 p.add_argument('--plans',type=Path,default=Path('cache/plans'))
 p.add_argument('--out',type=Path,default=Path('results'))
 a=p.parse_args()
 run(a.cache,a.plans,a.out)
