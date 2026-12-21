"""Independent reproduction of selected paired statistics. Use original paths as args."""
import csv,sys,json
from collections import defaultdict,Counter
from pathlib import Path
import numpy as np

original=Path(sys.argv[1]) if len(sys.argv)>1 else Path("orig")
ext=Path(sys.argv[2]) if len(sys.argv)>2 else Path("B17/E17")
def rd(path):
    with path.open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))
def arr(rows,key):
    return np.asarray([float(a[key]) for a in rows])
def panel(rows,*cols):
    p=defaultdict(list)
    for r in rows: p[tuple(r[c] for c in cols)].append(r)
    return p
def eq(a,b,atol=1e-9):
    np.testing.assert_allclose(a,b,atol=atol,rtol=0)
def pos(a): return np.maximum(0,a)
def least(a,b,s):
    # Quantile identity avoids the original discrete coverage integration.
    net=(np.mean(b)-np.mean(a))/s
    area=pos(np.sort(a)-np.sort(b)).mean()/s
    hit=np.mean(a==0)-np.mean(b==0)
    return net,area,hit,net-2*area+min(hit,0)
def data(i,f):return rd(original/'data'/('f%d'%i)/(f+'.csv'))
p=data(1,'parents')
c=data(1,'comparisons')
print('Double edits. N, median |departure|, parent count, alternatives and 4 mean regrets')
print(len(c),np.median(abs(arr(c,'additive')-arr(c,'observed'))),len(p),sum(arr(p,'n')),*[arr(p,k).mean() for k in ['additive','random_pair','random_challenger','top_two']])
x=json.loads((original/'data/f1/example.json').read_text())
s={a['site']:a['y'] for a in x['singles']}
print('Parent 5085. ID, additive score, recorded score')
for a in x['doubles']:
    print(a['id'],sum(s[t] for t in a['sites'])-x['y0'],a['y'])

g=data(2,'groups')
a,b=arr(g,'reads'),arr(g,'size')
print('Scaffold. Groups, slots, reads, skip, partial, complete, Whole hits, Flexible hits')
print(len(g),b.sum(),a.sum(),sum(a==0),sum((a>0)&(a<b)),sum(a==b),sum(arr(g,'whole')==0),sum(arr(g,'mix0')==0))
print('Partial fraction of improvement on each task')
for (task,),z in panel(g,'task').items():
    r=arr(z,'reads')
    w=arr(z,'prior')-arr(z,'mix0')
    print(task,w[(r>0)&(r<arr(z,'size'))].sum()/w.sum())
for k,sel in panel(g,'change').items(): print(*k,len(sel),sum(arr(sel,'mix0')!=arr(sel,'two')))

v=panel(rd(original/'Validation/results/group.csv'),'id','policy')
ints=rd(original/'Validation/results/intervals.csv')
print('Papp. Mean regret, exact hits, reads')
for k in ('mean','whole','robust','two','hit'):
    z=v['Papp',k]
    assert list(map(int,arr(z,'group')))==list(range(1,len(z)+1))
    print(k,arr(z,'regret').mean(),sum(arr(z,'regret')==0),sum(arr(z,'reads')))
a,b,d=[arr(v['Papp',k],'regret') for k in ('mean','whole','two')]
eq(a,arr(v['Papp','robust'],'regret'))
s=arr(v['Papp','mean'],'sigma')[0]
both=(a*b>0)
print('Papp. Both hit, Flexible only, Whole only, neither. Joint misses with Flexible closer, total gap on joint misses, overall gap, jump h')
print(sum((a==0)&(b==0)),sum((a==0)&(b>0)),sum((a>0)&(b==0)),sum(both),sum(a[both]<b[both]),(b-a)[both].sum(),(b-a).sum(),(b-a).sum()/(4*s))
m,n=np.mean(a>0),np.mean(b>0)
i,j=a[a>0].mean(),b[b>0].mean()
print('Papp. Mean on misses, relative frequency and severity terms',i,j,(m-n)*(i+j)/(2*b.mean()),(i-j)*(m+n)/(2*b.mean()))
print('Papp. Robust versus Top two. Mean gain, unfavorable area, hit change, least gain',*least(a,d,s))
h=0
for row in ints:
    if row['id']!='Papp' or row['A'] not in {'robust','mean'} or row['metric'] not in {'regret_difference','hit_difference','advantage'}:continue
    a,b=[arr(v['Papp',row[k]],'regret') for k in ['A','B']]
    n=len(a)
    # Recreate the specified seeded resampling distribution. Evaluate the
    # nonlinear statistic on each resampled distribution separately.
    weights=np.random.default_rng(92817).multinomial(n,np.full(n,1/n),size=10000)
    allidx=np.arange(n)
    stat={'regret_difference':lambda x,y:(x-y).mean(),'hit_difference':lambda x,y:(x==0).mean()-(y==0).mean(),'advantage':lambda x,y:least(x,y,s)[-1]}[row['metric']]
    def diff(idx):return stat(a[idx],b[idx])
    ll=[diff(np.delete(allidx,i)) for i in allidx]
    boot=[diff(np.repeat(allidx,w)) for w in weights]
    eq([diff(allidx),*np.quantile(boot,[.025,.975]),min(ll),max(ll)],[float(row[k]) for k in ('estimate','low','high','loo_min','loo_max')])
    h+=1
print('Confirmed original Papp point, percentile and leave-one-out summaries',h)

g=data(3,'groups')
d=arr(g,'for_reads')-arr(g,'int_reads')
print('Forest. Group count, changed allocations, moved reads',len(g),sum(d!=0),sum(pos(d)))
print('Task, adverse gain/cost, realized gain/cost, regret shift')
for (t,),z in panel(g,'task').items():
    def ratio(kind):
        x=arr(z,'int_'+kind)-arr(z,'for_'+kind)
        delta=arr(z,"for_reads")-arr(z,"int_reads")
        return x[delta>0].sum()/(-x[delta<0].sum())
    print(t,ratio('bound'),ratio('loss'),(arr(z,'for_loss')-arr(z,'int_loss')).mean())
g=data(4,'stability')
print('Isomer. Complete, discordant pairs',sum(arr(g,'complete')),sum(arr(g,'pair_disagreements')))
g=data(5,'profiles')
z=[r for r in g if 'x' in r['mask']]
print('Davis and KIBA. Profiles, lists changed, ties among changed',len(g),len(z),sum(arr(z,'fixed')==arr(z,'guarded')))
g=data(6,'pkis2_regret')
for k in ['2','4','8','16']:
    d=arr(g,'static741_'+k)-arr(g,'gauss_'+k)
    print('PKIS2. Budget, profiles, closer, worse, total, mean gain',k,len(g),sum(d>0),sum(d<0),sum(d),d.mean())

q=data(7,'paired')
g=panel(q,'src','A','B','k')
rev=cross=0
for r in data(7,'areas'):
    a,b=[arr(g[tuple(r[k] for k in ('src','A','B','k'))],col) for col in ('regret_A','regret_B')]
    h=np.sum(a==0)-np.sum(b==0)
    rev+=int(h*(b-a).mean()<0)
    t=np.unique(np.r_[a,b,0])
    c=np.searchsorted(np.sort(a),t,'right')-np.searchsorted(np.sort(b),t,'right')
    cross+=int(min(c)<0<max(c))
    eq([len(a),h,min(c),max(c)],[float(r[k]) for k in ('n','exact_diff','min_diff','max_diff')])
    if r['better']=='B':a,b=b,a
    assert (b-a).mean()>=-1e-9
    w=pos(b-a).mean()
    loss=pos(a-b).mean()
    p=pos(np.sort(b)-np.sort(a)).mean()
    n=pos(np.sort(a)-np.sort(b)).mean()
    eq([w,loss,p,n,w-p,loss-n],[float(r[k]) for k in ('win','loss','pos','neg','cancel','cancel')],2e-8)
print('Paired checks. Rows, contrasts, opposing directions, crossing curves',len(q),len(g),rev,cross)

summ=rd(ext/'bridge/policies.csv')
checked=0
print('Method comparison. G, standardized mean gain vs Top two, unfavorable area, hit difference, M3, zero of lower envelope (if positive at slope 1)')
for (name,),z in panel(summ,'panel').items():
    f='PappExtra' if name=='PappStrict' else name
    folder='strict' if name=='PappStrict' else ('new' if (ext/'new/losses'/(f+'.csv')).exists() else 'bridge')
    rows=panel(rd(ext/folder/'losses'/(f+'.csv')),'policy')
    def vec(k):
        y=sorted(rows[(k,)],key=lambda r:int(r['group']))
        assert len(y)==int(z[0]['groups']) and len(set(r['group'] for r in y))==len(y)
        eq(arr(y,'weight'),1)
        return arr(y,'regret')
    b=vec('two')
    for r in z:
        a=vec(r['policy'])
        s=float(r['scale'])
        m,n,h,l=least(a,b,s)
        eq([a.mean(),sum(a==0),np.mean(a==0),(a-b).mean(),h,l,-m],[float(r[k]) for k in ('regret','hits','hit_rate','dR','dH','M','dRscaled')])
        checked+=1
        if r['policy']=='new' and name in ['ExternalPapp','PappExtra','PappStrict','EC218','EC235','EC3979','EC4616','AqSol','LogD']:
            print(name,len(a),m,n,h,l,1+(m+min(h,0))/n if (n>0 and m+min(h,0)>0) else ('infinite' if m+min(h,0)>0 else 'none'))
    if name=='PappStrict':
        a,d=vec('GIBBON'),vec('VTL')
        print('Strict GIBBON minus VTL',a.mean()-d.mean(),sum(a==0),sum(d==0))
print('All per-policy checks',checked)
ns=nt=nb=0
for folder in ['results','new_results','strict_results']:
    base=ext/'m16'/folder
    stages={}
    for r in rd(base/'stages.csv'):
        y=lambda k:float(r[k])
        m,n,h=y('mean_gain'),y('neg_area'),y('hit_gain')
        eq([m,min(0,h),m-2*n+min(0,h)],[y('expansion')-y('skip_cost'),y('hit_term'),y('least')])
        stages[r['id'],r['stage']]=y('least')
        ns+=1
    for r in rd(base/'panels.csv'):
        y=lambda k:float(r[k])
        p,f,o=[stages[r['id'],k] for k in 'PFO']
        eq([p,f,o,f-p,o-p],[y(k) for k in ['priced','unpriced','recorded','unprice','total_shift']])
        eq(o-p,sum(y(k) for k in ['unprice','expansion_error','skip_effect','area_effect','hit_effect']))
        nt+=1
    for r in rd(base/'bounds.csv'):
        y=lambda k:float(r[k])
        u,v,q=y('mean_shift'),y('gap_l1'),y('atom_shift')
        x,w=[stages[r['id'],k] for k in r['transition'].split('_')]
        eq([w-x,2*u-v+min(0,q),2*u+v+max(0,q)],[y('actual'),y('lower'),y('upper')])
        assert y('lower')-1e-9<=w-x<=y('upper')+1e-9
        nb+=1
print('Reconciled stage, panel, bound rows',ns,nt,nb)
