"""Reconstruct calibration prices, exact allocation, and the acceptance test.
Requires numpy and scipy and the archived bench, new and strict files.
Usage: python -B check_calibration.py B17/R13/bench B17/E17
"""
import os,sys,json
from pathlib import Path
os.environ.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc
old=Path(sys.argv[1]) if len(sys.argv)>1 else Path('B17/R13/bench')
ext=Path(sys.argv[2]) if len(sys.argv)>2 else Path('B17/E17')
def load(f):return json.loads(f.read_text())
def prices(training,x,skip):
    # Compute matrices at every nominal gain. Direct scaffold jackknife.
    n=len(training)
    y=np.concatenate([np.array(r['y'][:1] if skip else r['y'][1:]) for r in training])
    u=np.concatenate([np.array(r['x'][:1] if skip else r['x'][1:]) for r in training])
    count=np.array([1 if skip else len(r['x'])-1 for r in training])
    mass=1/np.repeat(count,count)
    first=np.r_[0,count.cumsum()[:-1]]
    c=np.log(x[:,None]+.01)-np.log(u[None,:]+.01)
    factor=mass[None,:]/(1+c*c)
    alpha=np.add.reduceat(y[None,:]*factor,first,axis=1)
    beta=np.add.reduceat(u[None,:]*factor,first,axis=1)
    # Distribute the prior evenly over all retained development scaffolds.
    prior=8*np.add.reduceat(u*mass,first)
    def ratio(a,b):return np.divide(a,b,out=np.ones_like(a),where=b>1e-15)
    p=ratio((alpha+prior/n).sum(axis=1),(beta+prior/n).sum(axis=1))
    def leave(t):
        z=t+prior/(n-1)
        return z.sum(axis=1,keepdims=True)-z
    loo=ratio(leave(alpha),leave(beta))
    return p,np.sqrt(n-1)*np.std(loo,axis=1)
def draw(src,i,s):
    n=len(src['ids'])
    v=qmc.Sobol(n,scramble=True,seed=741+i).random(4096)
    e=ndtri(np.clip(v,1e-14,1-1e-14))@np.linalg.cholesky(.75*np.array(src['K'])+.25*np.eye(n)).T
    scores=np.array(src['mu'])/s+np.vstack((e,-e))
    return scores.max(axis=1)[:,None]-np.maximum.accumulate(scores,axis=1)
def check(x,y):
    if np.max(np.abs(np.asarray(x)-np.asarray(y)))>1e-9:raise ValueError((x,y))
def check_panel(base,file):
    archive=load(file)
    keys=archive['donor']
    parent=old if keys=='Papp' else base
    training=load(parent/'development'/(keys+'.json'))
    inputs=load(base/'input'/file.name)
    g=len(inputs['targets'])
    choices=[draw(a,i,inputs['sigma']) for i,a in enumerate(inputs['targets'])]
    val=np.concatenate([(z[:,1,None]-z).mean(axis=0) for z in choices])
    cost=np.concatenate([np.r_[0,np.arange(2,z.shape[1]+1)] for z in choices])
    point=np.ones(len(val))
    se=np.zeros(len(val))
    for skip,k in [(True,cost==0),(False,cost>2)]:
        point[k],se[k]=prices(training,abs(val[k]),skip)
    multipliers=np.maximum(0,point+np.where(cost>2,-se,se))
    acts=[row for rows in archive['actions'] for row in rows]
    for a,key in [(cost,'reads'),(val,'nominal'),(point,'point_price'),(se,'se'),(multipliers,'stress_price')]:check(a,[row[key] for row in acts])
    # Keep a complete allocation in each cost state, in reverse tie order.
    states={0:(0.,())}
    start=0
    for z in choices:
        frontier={}
        for i in range(start,start+z.shape[1]):
            for b,(v,path) in states.items():
                k=b+cost[i]
                if k>2*g:continue
                v2=v+multipliers[i]*val[i]
                if k not in frontier or v2>frontier[k][0]:frontier[k]=(v2,(*path,i))
        states=frontier
        start+=z.shape[1]
    v,path=states[2*g]
    check(v/g,archive['gate']['stress']['weighted_mean'])
    chosen=cost[list(path)]
    actual=[len(a) for a in archive['plans']['stress'][0]['sets']]
    # A different path would be harmless on an exact tie, but verify anyway.
    check(chosen,actual)
    ww=multipliers[list(path)]
    a=np.stack([z[:,max(j-1,0)] for j,z in zip(chosen,choices,strict=True)])
    b=np.stack([z[:,1] for z in choices])
    # Signed CDF relative to Top two. Use the 1-Wasserstein identity.
    q=(a!=b)
    w=np.broadcast_to(ww[:,None],a.shape)[q]/a.size
    x,y=a[q],b[q]
    t=np.r_[x,y]
    order=np.argsort(t)
    dist=np.diff(t[order])@np.abs(np.cumsum(np.r_[w,-w][order]))[:-1]
    inc=w@(y-x)
    atom=w@((x==0).astype(float)-(y==0))
    score=2*inc-dist+min(0,atom)
    check(score,archive['gate']['stress']['minimum'])
    assert bool(score>1e-9)==archive['gate']['new']['accepted']
    check(chosen if score>1e-9 else np.full(g,2),[len(a) for a in archive['plans']['new'][0]['sets']])
    print(','.join(map(str,[base.name,file.stem,g,len(acts),sum(chosen==0),sum(chosen>2),v/g,score,int(score>1e-9)])),flush=True)
print('series,panel,groups,options,planned_skips,planned_expansions,priced_mean_gain,priced_least_gain,accepted')
for base in (old,ext/'new',ext/'strict'):
    for file in sorted((base/'plans').glob('*.json')):check_panel(base,file)
