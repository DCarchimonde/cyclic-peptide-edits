"""Structure-only exact optimisation check and distinct-connectivity sensitivity."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import rdBase
from threadpoolctl import threadpool_limits
import multicentre_lock as L
from multicentre_lock import m,pa,DIR,bench
from exact_prefix import solve,objective

def run(x,out):
    out.mkdir(parents=True,exist_ok=True)
    anchor=pd.read_csv(DIR/'lock/orders.csv')
    tab=[]
    ledger=[]
    def record(label,order,policy,k,mode):
        for slot,(i,j) in enumerate(order):
            ledger.append(dict(held=label,restrict=mode,policy=policy,cost=2*k,slot=slot+1,
                               left=x.pair_id[i],right=x.pair_id[j]))
    k,s,h=L.matrices(x)
    for held,group in x.groupby('cluster'):
        ref=x[x.cluster!=held]
        q=L.menus(group)
        old=anchor.loc[(anchor.arm=='external')&(anchor.held==held)]
        for field in ['backbone','flat']:
            f=x.assign(backbone=x[field])
            plans,a,pairs=L.choices(k,s,h,ref,q,f)
            bb=f.backbone.to_numpy()[pairs[:,0]]
            for name,order in plans.items():
                if field=='backbone':
                    np.testing.assert_array_equal(old.loc[old.policy==name,'left'],x.pair_id[order[:,0]])
                else:
                    for t in range(1,9):record(held,order[:t],name,t,field)
            left,right=pairs.T
            i,j,w=pa._contrasts(q,len(k))
            u=k[:,left]-k[:,right]
            v=s[:,left]-s[:,right]
            r=u[left]-u[right]+.25*np.eye(len(pairs))
            cross=((u[i]-u[j]).T*w)@(v[i]-v[j])
            eig,vec=np.linalg.eigh((cross+cross.T)/2)
            p=(vec*np.maximum(eig,0))@vec.T
            b=np.sum((h[left]-h[right])**2,axis=1)/np.diag(r)
            opt,visited,single=solve(r,bb,8,positive=p,bonus=b,alpha=a)
            d,aligned=opt
            def value(order,index):
                return objective(r,p,b,a,order)[index]
            def lookup(policy):
                return np.array([np.flatnonzero(left==item)[0] for item in plans[policy][:,0]])
            gd,ex,lead=map(lookup,['greedy','exchange','leading'])
            for label,order,t in [('D_nested',d,0),('leading_exact',aligned,1)]:
                assert abs(value(order[0],t)-order[1])<1e-10
                for l in range(1,9):record(held,pairs[order[0][:l]],label,l,field)
            for l,(j,_) in enumerate(single,1):record(held,pairs[j],'D_fixed',l,field)
            gaps=[v-np.linalg.slogdet(r[np.ix_(gd[:l],gd[:l])])[1] for l,(_,v) in enumerate(single,1)]
            assert min(gaps)>-1e-10
            tab.append(dict(held=held,restrict=field,subsets=visited,
                 greedy_gap=d[1]-value(gd,0),exchange_gap=d[1]-value(ex,0),
                 leading_gap=aligned[1]-value(lead,1),
                 greedy_positions_changed=int(sum(d[0]!=gd)),
                 leading_positions_changed=int(sum(aligned[0]!=lead)),
                 fixed_improved=sum(z>1e-10 for z in gaps),fixed_max=max(gaps)))
    df=pd.DataFrame(tab)
    print(df.to_string(index=False))
    df.to_csv(out/'gaps.csv',index=False,float_format='%.12g')
    pd.DataFrame(ledger).to_csv(out/'sets.csv',index=False)
    bench.save(out/'manifest.json',{p.name:bench.digest(p) for p in (out/'sets.csv',out/'gaps.csv',
        Path(__file__),Path(__file__).with_name('exact_prefix.py'),DIR/'lock/lock.json')})

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--out',required=True,type=Path)
    with threadpool_limits(limits=1),rdBase.BlockLogs():
        x=L.qualify(m.build())
        run(x.loc[x.role=='eligible'].reset_index(drop=True),a.parse_args().out)
