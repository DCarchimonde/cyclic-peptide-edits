"""Development-only whole-menu purchasing under shared product costs."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import rdBase
from threadpoolctl import threadpool_limits
import multicentre_lock as L

TOL=1.e-7
FRACTIONS=((0,1),(1,20),(1,10),(1,5),(1,4),(1,3),(1,2),(3,4),(1,1))
SEED=20261214
N=32
W=('coverage','ties_first','closest','largest','calibrated')
QUANT=10**6
SECOND=10**7


def data():
    f=L.bank_data().reset_index(drop=True)
    assert len(f)==2336 and f.group_id.nunique()==1094 and f.pair_id.is_unique
    h=np.array([L.state(r)[1] for r in f.itertuples()],float)
    x=pd.DataFrame(h,columns=['h3','h2','h1'])
    f[x.columns]=x-x.groupby(f.group_id).transform('mean')
    return f


def observed(f):
    raw=pd.read_csv(L.m.EDITS,usecols=['pair_id','source','variant_y','variant_record_ids'])
    ans=raw[raw.source.isin(set(f.source))].set_index('pair_id',verify_integrity=True).loc[f.pair_id]
    for k in ['variant_y','variant_record_ids']:
        assert ans[k].groupby(f.variant_id.values).nunique().max()==1
    assert ans.variant_record_ids.nunique()==f.variant_id.nunique()
    return ans.variant_y.to_numpy()


def prior(d,y,q):
    x=d[['h3','h2','h1']].values
    c=y-pd.Series(y).groupby(d.group_id.values).transform('mean').to_numpy()
    w=np.linalg.solve(x.T@x+1.5*np.eye(3),x.T@c)
    return q[['h3','h2','h1']].values@w


def summarize(f,scores):
    ids=L.menus(f)
    p=np.zeros(len(f))
    top_gap=[]
    for j in ids:
        best=np.sort(scores[j])
        top_gap.append(best[-1]-best[-2])
        win=best[-1]-scores[j]<=TOL
        p[j]=win/win.sum()
    gap=np.array(top_gap)
    gap[gap<=TOL]=0.
    size=np.array(list(map(len,ids)))
    cell=3*(size>2)+(gap>0).astype(int)+(gap>.1)
    return ids,p,gap,cell


def regret(groups,y,p):
    loss=[]
    for ix in groups:
        diff=y[ix].max()-y[ix]
        loss.append((p[ix]@diff,p[ix]@(diff<=TOL)))
    return np.array(loss).T


def calibration(d,y):
    pred=np.full(len(d),np.nan)
    for s in d.protocol_id.unique():
        sel=(d.protocol_id==s).to_numpy()
        pred[sel]=prior(d[~sel],y[~sel],d[sel])
    assert np.isfinite(pred).all()
    groups,p,_,cell=summarize(d,pred)
    loss=regret(groups,y,p)[0]
    counts=np.bincount(cell,minlength=6)
    total=np.bincount(cell,weights=loss,minlength=6)
    expected=(total+10*loss.mean())/(counts+10)
    return expected,counts


def components(sets):
    """(cost, indices of resolved menus) for every union in each component."""
    link=defaultdict(set)
    for i,a in enumerate(sets):
        for k in a:link[k].add(i)
    remaining=set(range(len(sets)))
    while remaining:
        ix={min(remaining)}
        while True:
            more=set().union(*(link[k] for i in ix for k in sets[i]))
            if more==ix:break
            ix=more
        remaining-=ix
        universe=set().union(*(sets[i] for i in ix))
        assert len(universe)<=6 and len(ix)<=6
        unions={frozenset()}
        for i in sorted(ix):
            unions|={s|sets[i] for s in unions}
        ordered=sorted(unions,key=lambda z:(len(z),sorted(z)))
        yield [(len(z),[i for i in sorted(ix) if sets[i]<=z]) for z in ordered]


def optimum(blocks,weights,budgets):
    """Independent exact-cost value check, without the random secondary objective."""
    mat=np.zeros((len(weights),1),np.int64)
    for rows in blocks:
        new=np.full((len(mat),mat.shape[1]+rows[-1][0]),-10**16,np.int64)
        for cost,ix in rows:
            slab=new[:,cost:cost+mat.shape[1]]
            np.maximum(slab,mat+weights[:,ix].sum(axis=1)[:,None],out=slab)
        mat=new
    return np.maximum.accumulate(mat,axis=1)[:,budgets]


def select(blocks,weights,tiebreak,budgets):
    """Capacity DP with traceback. The secondary sum is strictly below SECOND."""
    total=budgets[-1]
    nrun,n=tiebreak.shape
    assert int(tiebreak.max())*n<SECOND
    pair=(weights[:,None,:]*SECOND+tiebreak).reshape(-1,n)
    assert int(pair.max())*n<np.iinfo(np.int64).max
    shape=(len(pair),total+1)
    val=np.zeros(shape,np.int64)
    take=np.zeros((len(blocks),*shape),dtype='uint8')
    for k,rows in enumerate(blocks):
        nxt=val.copy()
        for j,(cost,ix) in enumerate(rows[1:],1):
            candidate=val[:,:-cost]+pair[:,ix].sum(axis=1)[:,None]
            better=candidate>nxt[:,cost:]
            take[k,:,cost:][better]=j
            np.maximum(nxt[:,cost:],candidate,out=nxt[:,cost:])
        val=nxt
    choice=np.zeros((len(pair),len(budgets),n),bool)
    budget=np.tile(budgets,(len(pair),1))
    r=np.arange(len(pair))[:,None]
    for k in reversed(range(len(blocks))):
        rows=blocks[k]
        picked=take[k,r,budget]
        for j,(cost,ix) in enumerate(rows[1:],1):
            flag=picked==j
            budget[flag]-=cost
            for i in ix:choice[:,:,i]|=flag
    assert (budget>=0).all()
    np.testing.assert_array_equal((choice*pair[:,None,:]).sum(axis=2),val[:,budgets])
    return choice.reshape(len(weights),nrun,len(budgets),n)


def traversal(sets,orders,budgets):
    """A product already bought for another menu is free."""
    n=len(sets)
    answer=np.zeros((len(orders),len(budgets),n),bool)
    answer[:,-1,:]=True
    for k,order in enumerate(orders):
        for b,cap in enumerate(budgets[1:-1],1):
            purchased=set()
            for i in order:
                if len(purchased)+len(sets[i]-purchased)<=cap:
                    purchased.update(sets[i])
            answer[k,b]=[s<=purchased for s in sets]
    return answer


def union_costs(panel,sets,total,budgets):
    """Rebuild all purchased sets from a closure and verify every completed menu."""
    x=np.zeros((*panel.shape[:2],total),bool)
    for i,s in enumerate(sets):
        for k in s:x[:,:,k]|=panel[:,:,i]
    for i,s in enumerate(sets):
        assert np.array_equal(panel[:,:,i],x[:,:,sorted(s)].all(axis=2))
    cost=x.sum(axis=2)
    assert (cost<=budgets).all() and panel[:,-1].all() and not panel[:,0].any()
    return cost


def freeze(d,q,seed):
    assert not set(q.source)&set(d.source) and not set(q.variant_id)&set(d.variant_id)
    y=observed(d)
    risk,cell_counts=calibration(d,y)
    groups,p,gap,cell=summarize(q,prior(d,y,q))
    tied=gap==0.
    n=len(groups)
    scale=gap/max(gap.max(),TOL)
    # Unit rewards are integer multiples of 1e-6. One tie outweighs all menu counts.
    weight=np.rint(QUANT*np.array([np.ones(n),1+(n+1)*tied,2-scale,1+scale,risk[cell]])).astype(np.int64)
    assert weight.min()>0
    index={v:i for i,v in enumerate(sorted(q.variant_id.unique()))}
    sets=[frozenset(index[q.variant_id[i]] for i in ix) for ix in groups]
    assert all(len(ix)==len(s) for ix,s in zip(groups,sets,strict=True))
    total=len(index)
    budgets=np.array([total*a//b for a,b in FRACTIONS])
    blocks=list(components(sets))
    expected=optimum(blocks,weight,budgets)
    rng=np.random.default_rng(seed)
    priority=rng.integers(0,8192,(N,n))
    pieces=[select(blocks,weight,r,budgets) for r in np.split(priority,4)]
    picked=np.concatenate(pieces,axis=1)
    plans={}
    for w,name in enumerate(W):
        z=picked[w]
        assert np.all(z@weight[w]==expected[w])
        plans[name]=z
    for key,criterion in [('ties_order',~tied),('closest_order',gap),('largest_order',-gap)]:
        # Quantize only to suppress floating differences in otherwise equal contrasts.
        orders=[np.lexsort((-r,np.round(criterion.astype(float),12))) for r in priority]
        plans[key]=traversal(sets,orders,budgets)
    plans['random_order']=traversal(sets,[rng.permutation(n) for _ in range(512)],budgets)
    costs={name:union_costs(plan,sets,total,budgets) for name,plan in plans.items()}
    summary=dict(options=len(q),menus=n,products=total,protocols=q.protocol_id.nunique(),
                 top_ties=int(tied.sum()),gap_max=float(gap.max()),seed=seed,
                 component_sizes=dict(sorted(Counter(b[-1][0] for b in blocks).items())),
                 donor_calibration_menus=cell_counts.tolist(),donor_risks=risk.tolist(),
                 masks_sha256={name:sha256(np.packbits(m).tobytes()).hexdigest() for name,m in plans.items()})
    return groups,p,tied,plans,costs,budgets,summary


def score(q,packet):
    groups,p,tied,plans,costs,budgets,summary=packet
    source=q.source.iat[0]
    loss,hit=regret(groups,observed(q),p)
    protocol=np.array([q.protocol_id.iloc[j[0]] for j in groups])
    _,pid,freq=np.unique(protocol,return_inverse=True,return_counts=True)
    protocol_weight=1/freq[pid]/len(freq)
    summary.update(prior_tied_regret=float(loss[tied].mean()) if tied.any() else None,
                   prior_unique_regret=float(loss[~tied].mean()) if (~tied).any() else None)
    rows=[]
    for name,mask in plans.items():
        for k,(a,b) in enumerate(FRACTIONS):
            m=mask[:,k]
            residual=(~m)*loss
            draw=residual.mean(axis=1)
            rows.append(dict(source=source,policy=name,budget=f'{a}/{b}',cap=budgets[k],
                 spent=costs[name][:,k].mean(),menus_resolved=m.sum(axis=1).mean(),
                 ties_resolved=m[:,tied].sum(axis=1).mean(),coverage=m.mean(),
                 regret=draw.mean(),regret_protocol=(residual@protocol_weight).mean(),
                 hit=(m+(~m)*hit).mean(),fraction_recovered=1.-draw.mean()/loss.mean(),
                 draw_sd=draw.std(ddof=1),repeats=len(m)))
    return rows,summary


def run(out):
    d=data()
    by={s:z.reset_index(drop=True) for s,z in d.groupby('source')}
    assert len(by)==2
    audit=L.separation(*by.values())
    assert not any(audit.values())
    frozen={}
    for i,(s,q) in enumerate(by.items()):
        donor,=set(by)-{s}
        frozen[s]=freeze(by[donor],q,SEED+i)
    metadata={'overlap':audit,'reports':{}}
    records=[]
    for s,q in by.items():
        rows,summary=score(q,frozen[s])
        metadata['reports'][s]=summary
        records.extend(rows)
    frame=pd.DataFrame(records)
    out.mkdir(exist_ok=True,parents=True)
    (out/'audit.json').write_text(json.dumps(metadata,indent=2)+'\n')
    frame.to_csv(out/'curves.csv',float_format='%.12g',lineterminator='\n',index=False)
    print(frame[frame.budget=='1/4'].to_string(index=False))
    print('Verified all capacities and closures. DP optima agree with exact-cost recurrence.')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',required=True,type=Path)
    args=parser.parse_args()
    if not __debug__:raise RuntimeError('enable assertions')
    with rdBase.BlockLogs(),threadpool_limits(1):
        run(args.out)
