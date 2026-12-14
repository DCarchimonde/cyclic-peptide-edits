"""Post-readout influence diagnostics. Rebuild reference pools and rotate entire team contrasts."""
from itertools import combinations,product
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from rdkit import rdBase
from threadpoolctl import threadpool_limits
import multicentre_score as score
from multicentre_lock import DIR,base,pa,rs,qd,matrices,menus

def policies(k,s,h,ref,target,n):
    lib=menus(ref)
    pairs=np.stack([a for a in lib if len(a)==2])
    bb=ref.loc[pairs[:,0],'backbone'].to_numpy()
    if len(set(bb))<n:raise ValueError('unattainable budget')
    left,right=pairs.T
    u=k[:,left]-k[:,right]
    cov=qd.contrast_kernel(k,left,right,left,right)
    a=pa.PanelAllocator(k,s,h,lib)
    l,alpha=a.allocate(pairs,bb,menus(target),n)
    # Same pivots and exchange as the eight-stage reference baseline, truncated BEFORE exchange.
    diag=np.diag(cov).copy()
    avail=np.ones(len(bb),bool)
    updates=[]
    greedy=[]
    for _ in range(n):
        j=rs.study._choose(diag,bb,avail)
        col=cov[:,j].copy()
        for vec,scale in updates:col-=vec*vec[j]/scale
        scale=col[j]+base.RIDGE
        diag-=col*col/scale
        updates.append((col,scale))
        greedy.append(j)
    view=rs.cv.World(u[left]-u[right]+np.eye(len(bb))*base.RIDGE,np.empty((0,len(bb))),0.)
    e,_=rs.cv.exchange((view,),np.empty(0),bb,greedy,volume=True)
    return dict(greedy=pairs[greedy],exchange=pairs[e],leading=pairs[l])

def losses(x,t,k,order,Y):
    # Y columns are joint perturbations of the whole record, including the pool.
    left,right=order.T
    U=k[:,left]-k[:,right]
    R=U[left]-U[right]+base.RIDGE*np.eye(len(order))
    y=Y[left]-Y[right]
    weights=[]
    for ix in menus(t):
        g=x.loc[ix[0]]
        b=t[t.source==g.source]
        weights.append((ix,1/(t.source.nunique()*b.backbone.nunique()*
                            b[b.backbone==g.backbone].group_id.nunique())))
    assert abs(sum(v for _,v in weights)-1)<1e-10
    result=0.
    for cost in range(1,len(order)+1):
        z=U[:,:cost]@np.linalg.solve(R[:cost,:cost],y[:cost])
        for ix,w in weights:
            pred=z[ix]
            best=abs(pred-pred.max(axis=0))<=1e-7
            result=result+w*(Y[ix].max(axis=0)-(best*Y[ix]).sum(axis=0)/best.sum(axis=0))
    return result/len(order)

def run(x,y,out):
    out.mkdir(parents=True,exist_ok=True)
    clusters=np.array(sorted(x.cluster.unique()))
    k,s,h=matrices(x)
    sign=np.array(list(product([1,-1],repeat=len(clusters))))
    # Flip around a common midpoint for each cluster, preserving within-cluster gaps.
    centre=pd.Series(y).groupby(x.cluster).transform('mean').values[:,None]
    y0=(y[:,None]-centre)*sign[:,np.searchsorted(clusters,x.cluster)].T+centre
    assert np.allclose(y0[:,0],y)
    read=pd.read_csv(DIR/'readout/clusters.csv').query('arm=="external"')
    primary={}
    for held,target in x.groupby('cluster'):
        plans=policies(k,s,h,x[x.cluster!=held],target,8)
        for pol,order in plans.items():
            val=losses(x,target,k,order,y0)
            assert abs(val[0]-read.loc[(read.policy==pol)&(read.cluster==held),'regret'].item())<1.e-10
            primary[pol]=primary.get(pol,0)+val/len(clusters)
    p=pd.DataFrame(primary)
    p.insert(0,'signs',[''.join('+' if v>0 else '-' for v in row) for row in sign])
    p['delta']=p.leading-p.greedy
    p.to_csv(out/'reflections.csv',index=False,float_format='%.12g')
    print('Reflections, order',list(clusters),'as favorable',int((p.delta<=p.delta[0]+1e-10).sum()),len(p))
    # Common attainable budgets for removing zero, one and two clusters.
    rows=[]
    for n in [8,7,5]:
        for r in range(3):
            for deleted in combinations(clusters,r):
                keep=x[~x.cluster.isin(deleted)]
                sets=[(keep[keep.cluster!=held],t) for held,t in keep.groupby('cluster')]
                feasible=min(f[f.groupby('group_id').pair_id.transform('size')==2].backbone.nunique() for f,t in sets)
                if feasible<n:continue
                res={p:[] for p in ['greedy','exchange','leading']}
                for f,t in sets:
                    for pol,o in policies(k,s,h,f,t,n).items():
                        res[pol].append(losses(x,t,k,o,y[:,None]).item())
                values={z:np.mean(v) for z,v in res.items()}
                rows.append(dict(pairs=n,removed=r,deletion='|'.join(deleted) or 'none',
                   min_backbones=feasible,**values,delta=values['leading']-values['greedy'],
                   delta_exchange=values['leading']-values['exchange']))
    b=pd.DataFrame(rows)
    print(b.groupby(['pairs','removed']).delta.agg(['size','min','max','mean']))
    print(b[b.deletion=='2016_Hickey|2018_Kaneda'].to_string(index=False))
    b.to_csv(out/'refit.csv',index=False,float_format='%.12g')

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--out',required=True,type=Path)
    with threadpool_limits(limits=1),rdBase.BlockLogs():
        x=score.check()
        run(x,score.observed(x),a.parse_args().out)
