"""Additional gain from incomplete groups under two uncertain reads. Run from B_PAMPA."""
import os
for env in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[env]='1'
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from itertools import permutations, combinations
import argparse
import hashlib
import json
import sys
import numpy as np
import pandas as pd
from rdkit import rdBase
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts'))
import batch_scale as B

STRICT=ROOT/'results/closure/strict_pricing'
SCALE=ROOT/'results/value/scale'
GRID=(0.,.005,.01,.025,.05,.1,.15,.2,.4)
N=8192
SEED=20261214

@dataclass(frozen=True)
class Row:
    ids: tuple
    p: tuple
    w: float
    group: str
    full: bool

def view(data,gid,bought,ids,p,w):
    """Keep only the purchased identifiers, their probabilities and fixed group weight."""
    assert np.isclose(sum(p),1) and min(p)>=0 and w>0
    assert len(set(ids))==len(ids)>=2
    keep=[i for i,v in enumerate(ids) if v in bought]
    if len(keep)<2 or not any(p[i]>0 for i in keep):
        return
    data.append(Row(tuple(ids[i] for i in keep),tuple(p[i] for i in keep),
                    w,gid,len(keep)==len(ids)))

def history():
    slots=pd.read_csv(STRICT/'inputs/slots.csv')
    y=pd.read_csv(STRICT/'inputs/outcomes.csv').set_index('pair_id').centered_ticks/100
    slots['prod']=slots.source+'_'+slots.variant.astype(str)
    m=slots.groupby('group_id').ly_hours.transform('nunique')
    slots=slots[m<=1].copy()
    assert len(slots)==48 and slots.group_id.nunique()==21 and slots['prod'].nunique()==42
    y=y.loc[slots.pair_id].to_numpy()
    assert slots.assign(y=y).groupby('prod').y.nunique().max()==1
    values=dict(zip(slots['prod'],y))
    keys=slots.set_index('pair_id')['prod'].to_dict()
    orig=pd.read_csv(STRICT/'results/cells.csv').query(
        'pool=="matched_Ly_time" and policy=="safe" and radius==0')
    assert len(orig)==64 and len(orig.drop_duplicates(['team','cap']))==64
    menus=defaultdict(list)
    for r in orig.itertuples():
        frame=slots[slots.cluster==r.team]
        selected={keys[v] for v in r.bought.split()}
        assert len(selected)==r.items
        baseline=loss=0
        for gid,g in frame.groupby('group_id'):
            pool=frame[frame.source==g.source.iloc[0]]
            w=1/(frame.source.nunique()*pool.backbone.nunique()*
                 pool[pool.backbone==g.backbone.iloc[0]].group_id.nunique())
            p=(g.prior>=g.prior.max()-B.TOL).to_numpy(float)
            p/=p.sum()
            ids=g['prod'].tolist()
            view(menus[r.cap],gid,selected,ids,p,w/8)
            v=np.array([values[i] for i in ids])
            mask=np.array([i in selected for i in ids])
            baseline+=w*(v.max()-v)@p
            v2=v.copy()
            if mask.any(): v2[mask]=v[mask].max()
            loss+=w*(v.max()-v2)@p
        assert abs(baseline-r.baseline)<1e-10 and abs(loss-r.regret)<1e-10
    combined=[Row(r.ids,r.p,r.w/8,r.group,r.full) for cells in menus.values() for r in cells]
    yield 'history','all',values,combined
    for cap,rows in sorted(menus.items()):
        yield 'history',str(cap),values,rows

def development():
    f=B.data()
    orders=json.loads((SCALE/'partial_orders.json').read_text())
    curve=pd.read_csv(SCALE/'partial_curves.csv').query('policy=="partial_bound"')
    for study,q in f.groupby('source'):
        donor=f[f.source!=study].reset_index(drop=True)
        q=q.reset_index(drop=True)
        score=B.prior(donor,B.observed(donor),q)
        groups,prior,*_=B.summarize(q,score)
        values=dict(zip(q.variant_id,B.observed(q)))
        for o in orders:
            if o['source']!=study: continue
            menu=[]
            selected=set(o['products'])
            for ix in groups:
                view(menu,q.group_id.iloc[ix[0]],selected,
                     q.variant_id.iloc[ix].tolist(),prior[ix],1/len(groups))
            row=curve[(curve.source==study)&(curve.cap==o['cap'])].iloc[0]
            assert len(selected)==row.spent
            check=sum(x.w*sum(p*(max(values[j] for j in x.ids)-values[i])
                          for i,p in zip(x.ids,x.p)) for x in menu if not x.full)
            assert abs(check-(row.regret_full_only-row.regret))<1e-10
            yield study.split('_')[1],o['budget'],values,menu

def connected(rows):
    """Connected components of purchased products linked by an incomplete choice."""
    buckets=defaultdict(list)
    for i,r in enumerate(rows):
        for k in r.ids: buckets[k].append(i)
    avail=set(range(len(rows)))
    while avail:
        group={min(avail)}
        while True:
            more={j for i in group for k in rows[i].ids for j in buckets[k]}
            if more==group: break
            group=more
        avail-=group
        yield [rows[i] for i in sorted(group)]

def states(x,rows):
    """At first radius a>0 use all strict orders reached inside the open box.
    Store the right threshold a0 so this order is available iff a>a0.
    """
    keys=sorted({k for r in rows for k in r.ids})
    assert len(keys)<=6
    y=np.array([x[k] for k in keys])
    n=len(keys)
    ids={k:i for i,k in enumerate(keys)}
    v=np.zeros(n)
    fixed=np.zeros(n)
    parts=[]
    for r in rows:
        ix=np.array([ids[k] for k in r.ids])
        mass=r.w*np.array(r.p)
        v[ix]-=mass
        peak=np.argmax(y[ix])
        donors=y[ix]<y[ix[peak]]-1e-12
        fixed[ix[donors]]-=mass[donors]
        fixed[ix[peak]]+=mass[donors].sum()
        parts.append((ix,mass.sum()))
    all_order=[]
    for order in permutations(range(n)):
        z=y[list(order)]
        a0=max(0.,max(z[j]-z[i] for i,j in combinations(range(n),2)))/2
        delta=v.copy()
        for idx,p in parts:
            best=min(idx,key=order.index)
            delta[best]+=p
        assert abs(delta.sum())<1e-11
        all_order.append((a0,delta@y,abs(delta).sum()))
    return np.array(all_order),np.array([fixed@y,abs(fixed).sum()])

def worst(blocks,a,b):
    total=0.
    for arr,fixed in blocks:
        if a==0:
            total+=fixed[0]-b*fixed[1]
        else:
            ok=arr[:,0]<a-1e-12
            assert ok.any()
            total+=min(arr[ok,1]-b*arr[ok,2])
    return float(total)

def frontier(blocks,first,second):
    """Infimum r at which the incremental gain is no longer strictly positive."""
    def fn(r): return worst(blocks,r if first else 0,r if second else 0)
    if fn(0)<1e-12: return 0.
    hi=1.
    while fn(hi)>1e-12:
        hi*=2
        assert hi<1000
    lo=0.
    for _ in range(52):
        mid=(lo+hi)/2
        if fn(mid)>1e-12: lo=mid
        else: hi=mid
    return hi

def floor_guard(rows,x,r):
    gain=0.
    for row in rows:
        peak=max(x[i] for i in row.ids)
        for p,i in zip(row.p,row.ids):
            gap=peak-x[i]
            if gap>6*r+1e-12:
                gain+=row.w*p*(gap-4*r)
    return gain

def possible(Y,n,A,B,order,switches,bits,closed):
    """Difference constraints X_j <= X_i + c. Unit of X is a micro-log divided by n+2.
    Strict inequalities subtract one integer unit after this scaling.
    """
    scale=n+2
    edges=[]
    for k,v in enumerate(Y):
        edges.extend([(n,k,scale*(v+A)-int(not closed)),
                      (k,n,scale*(A-v)-int(not closed))])
    for i,j in zip(order,order[1:]):
        # In closed-box sensitivity use product ID as the secondary order.
        edges.append((i,j,-int(not closed or i>j)))
    for (i,j),moves in zip(switches,bits):
        # i is a possible donor to j.
        if moves: edges.append((j,i,-scale*B-1))
        else: edges.append((i,j,scale*B))
    dist=[0]*(n+1)
    for _ in range(n+1):
        changed=False
        for i,j,c in edges:
            if dist[j]>dist[i]+c:
                dist[j]=dist[i]+c
                changed=True
        if not changed:
            return np.array([d-dist[n] for d in dist[:n]],dtype=np.int64)
    return None

def branch_min(rows,x,r,cutoff,closed=True):
    """Grid only. Check both exact worst-case gain and an attaining first-read witness."""
    from itertools import product
    if r==0: return floor_guard(rows,x,0)
    keys=sorted({k for row in rows for k in row.ids})
    ix={k:i for i,k in enumerate(keys)}
    n=len(keys)
    y=np.array([x[k] for k in keys])
    ticks=[round(v*10**6) for v in [*y,r,cutoff]]
    assert max(abs(v*10**6-t) for v,t in zip([*y,r,cutoff],ticks))<1e-6
    Y,A,B=ticks[:-2],ticks[-2],ticks[-1]
    best=np.inf
    for order in permutations(range(n)):
        if any(Y[j]-Y[i]>2*A for i,j in combinations(order,2)): continue
        edges=defaultdict(float)
        for row in rows:
            j=min((ix[k] for k in row.ids),key=order.index)
            for k,p in zip(row.ids,row.p):
                if p>0 and ix[k]!=j: edges[ix[k],j]+=p*row.w
        for bits in product((False,True),repeat=len(edges)):
            first=possible(Y,n,A,B,order,edges,bits,closed)
            if first is None: continue
            delta=np.zeros(n)
            for (i,j),flag in zip(edges,bits):
                if flag:
                    delta[i]-=edges[i,j]
                    delta[j]+=edges[i,j]
            second=y-r*np.sign(delta)
            gain=delta@second
            # An independent evaluation on an actual admissible pair of readouts.
            assert max(abs(first-np.array(Y)*(n+2)))<=A*(n+2)
            assert list(order)==sorted(range(n),key=lambda i:(-first[i],i))
            got=0.
            for row in rows:
                j=max(sorted(ix[k] for k in row.ids),key=first.__getitem__)
                for k,p in zip(row.ids,row.p):
                    i=ix[k]
                    if first[j]-first[i]>(n+2)*B:
                        got+=row.w*p*(second[j]-second[i])
            assert abs(got-gain)<1.e-10
            best=min(best,gain)
    assert np.isfinite(best)
    return best

def analyze(name,cap,x,rows):
    partial=[r for r in rows if not r.full]
    blocks=[states(x,g) for g in connected(partial)]
    out=dict(study=name,cap=cap,active_partial=len(set(r.group for r in partial)),
             benefited=len(set(r.group for r in partial if any(p>0 and x[i]<max(
                  x[k] for k in r.ids)-1.e-12 for p,i in zip(r.p,r.ids)))),
             components=len(blocks),orders=sum(len(o) for o,f in blocks),
             incremental=worst(blocks,0,0),selection=frontier(blocks,True,False),
             evaluation=frontier(blocks,False,True),both=frontier(blocks,True,True))
    assert out['both']<=min(out['selection'],out['evaluation'])+1e-10
    grid=[]
    for r in GRID:
        aa=worst(blocks,r,0)
        bb=worst(blocks,0,r)
        ab=worst(blocks,r,r)
        point=gate=control=0.
        for comp in connected(partial):
            point+=branch_min(comp,x,r,0)
            gate+=branch_min(comp,x,r,4*r)
            control+=branch_min(comp,x,r,0,False)
        assert abs(control-ab)<1e-10
        floor=floor_guard(partial,x,r)
        assert gate>=floor-1e-10 and point<=ab+1e-10
        grid.append(dict(study=name,cap=cap,r=r,selection=aa,evaluation=bb,both=ab,
                         closed_point=point,closed_gate=gate,guarded_floor=floor))
    assert all(grid[i]['both']<=grid[i-1]['both']+1.e-10 for i in range(1,len(grid)))
    return out,grid

def expected(rows,x,s,threshold):
    """Integrate winner given the winning read. The second draw averages to x."""
    from scipy.special import ndtr
    from scipy.integrate import quad
    total=0.
    for row in rows:
        if row.full: continue
        y=np.array([x[i] for i in row.ids])
        for i,p in enumerate(row.p):
            if not p: continue
            for j,v in enumerate(y):
                if i==j: continue
                gap=v-y[i]
                if not s:
                    # Tied winners have identical evaluation values at s=0.
                    probability=float(j==np.argmax(y) and gap>threshold)
                elif len(y)==2:
                    probability=ndtr((gap-threshold)/(s*np.sqrt(2)))
                else:
                    dif=v-y
                    dif[i]-=threshold
                    dif=np.delete(dif,j)/s
                    def integrand(z):
                        return np.exp(-.5*z*z)/np.sqrt(2*np.pi)*np.prod(ndtr(z+dif))
                    probability=quad(integrand,-12.,12.,epsabs=1e-11)[0]
                total+=row.w*p*gap*probability
    return total

def paired(name,cap,x,rows,seed):
    rng=np.random.default_rng(seed)
    ids=sorted({k for row in rows for k in row.ids})
    z={k:rng.standard_normal((2,N)) for k in ids}
    results=[]
    for s in GRID:
        for mode,threshold in [('point',0.),('gap2sd',2*s)]:
            extra=np.zeros(N)
            done=np.zeros(N)
            for row in rows:
                first,future=np.array([x[k]+s*z[k] for k in row.ids]).transpose(1,0,2)
                top=first.argmax(axis=0)
                z1=np.take_along_axis(first,top[None,:],axis=0)[0]
                z2=np.take_along_axis(future,top[None,:],axis=0)[0]
                change=done if row.full else extra
                for i,p in enumerate(row.p):
                    if p: change += row.w*p*(z2-future[i])*(z1-first[i]>threshold)
            exact=expected(rows,x,s,threshold)
            mcse=np.std(extra,ddof=1)/np.sqrt(N)
            assert abs(extra.mean()-exact)<6*mcse+1.e-11
            lo,hi=np.quantile(extra,[.025,.975])
            results.append(dict(study=name,cap=cap,sigma=s,rule=mode,
                         gain_complete_over_prior=done.mean(),
                         gain_all_over_prior=(extra+done).mean(),
                         extra_exact=exact,extra_mean=extra.mean(),extra_mcse=mcse,
                         q025=lo,q975=hi,negative_share=np.mean(extra<-1e-12),
                         positive_share=np.mean(extra>1e-12)))
    return results

def cross_read():
    path=ROOT/'results/closure/repeat'
    info=json.loads((path/'checks.json').read_text())['NH']
    tab=pd.read_csv(ROOT/'results/value/external/results/paired_measurements.tsv',
                    sep='\t').set_index('hosono').loc[info['labels']]
    directions=pd.read_csv(path/'directions.csv')
    h=np.log10(tab.hosono_2023_fig2c.to_numpy())-6.
    g=np.log10(tab[['ghosh_set1','ghosh_set2','ghosh_set3']].mean(axis=1).to_numpy())-6.
    w=tab.wang_archive_log10.to_numpy()
    score=np.array(info['scores'])
    out=[]
    for n,ii,table in [(5,np.arange(5),{'Hosono':h,'Ghosh':g}),
                  (3,np.where(np.isfinite(w))[0],{'Hosono':h,'Ghosh':g,'Wang':w})]:
        p=(score[ii]>=max(score[ii])-1.e-7)
        for prior,probs in [('NH',p/p.sum()),('uniform',np.ones(n)/n)]:
            for read,test in permutations(table,2):
                a,b=table[read][ii],table[test][ii]
                gains=[]
                for i,j in combinations(range(n),2):
                    # Choice sees the purchased pair and the original prior only.
                    move=(probs[i] if a[i]<a[j] else (-probs[j] if a[i]>a[j] else 0.))
                    gains.append(move*(b[j]-b[i]))
                ref=directions.loc[(directions['case']=='methyl_'+str(n))&
                      (directions.prior==prior)&(directions['read']==read)&
                      (directions['test']==test)&(directions.k==2)&(directions.r==0)]
                assert len(ref)==1 and abs(np.mean(gains)-ref.repeat_gain.iloc[0])<1e-10
                out.append(dict(n=n,prior=prior,read=read,test=test,
                            pairs=len(gains),mean_gain=np.mean(gains),
                            improved=sum(v>1e-12 for v in gains),
                            worsened=sum(v< -1e-12 for v in gains)))
    return out

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',required=True,type=Path)
    dest=parser.parse_args().out
    dest.mkdir(parents=True,exist_ok=False)
    tables={'frontiers':[], 'bounds':[], 'paired':[], 'CP1':cross_read()}
    seeds={'history':SEED,'Townsend':SEED+1,'Kelly':SEED+2}
    for case in [*history(),*development()]:
        out,grid=analyze(*case)
        tables['frontiers'].append(out)
        tables['bounds'].extend(grid)
        if case[1] in ('all','1/2'):
            tables['paired'].extend(paired(*case,seeds[case[0]]))
    for name,table in tables.items():
        pd.DataFrame(table).to_csv(dest/(name+'.csv'),index=False,float_format='%.10g',lineterminator='\n')
    files=[STRICT/'inputs/slots.csv',STRICT/'inputs/outcomes.csv',STRICT/'results/cells.csv',
       SCALE/'partial_orders.json',SCALE/'partial_curves.csv',ROOT/'results/pairs/edits.csv',
       ROOT/'results/closure/repeat/directions.csv', ROOT/'results/closure/repeat/checks.json',
       ROOT/'results/value/external/results/paired_measurements.tsv']
    check=dict(input_sha256_lf={str(p.relative_to(ROOT)):hashlib.sha256(
           p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in files},
           seeds=seeds,draws=N,counts={k:len(v) for k,v in tables.items()},
           history_cells_checked=64,development_points_checked=18,
           CP1_direction_means_checked=16)
    (dest/'checks.json').write_text(json.dumps(check,indent=2,sort_keys=True)+'\n')
    print(check['counts'])
if __name__=='__main__':
    with rdBase.BlockLogs(): main()
