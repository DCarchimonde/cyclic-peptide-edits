"""Regenerate filtered pooled robustness bounds with upstream MILP, including reference/query coupling."""
from argparse import ArgumentParser
from pathlib import Path
import sys,os
import numpy as np
import pandas as pd
from replay import X,Y,grids,P,K
refs=['leading','greedy','exchange']
class Panel:
    def __init__(self,ver):
        data=X[X[ver]==1]
        groups=[g.index.to_numpy() for _,g in data.groupby('group_id',sort=False)]
        self.groups=groups
        self.teams=[X.at[m[0],'cluster'] for m in groups]
        table=dict((X.at[m[0],'group_id'],i) for i,m in enumerate(groups))
        self.size=np.array(list(map(len,groups)))
        self.keys=X['product'].to_numpy()
        self.Q=np.zeros((len(groups),max(self.size)),dtype=int)
        self.w=np.zeros(len(groups))
        self.c=np.zeros((3,8,*self.Q.shape,46))
        self.orders={}
        D=np.eye(46)[self.keys]
        for team,p,b,g,ids,M,w in grids(ver,refs):
            h=refs.index(p)
            m=table[g]
            self.w[m]=8*w
            self.Q[m,:len(ids)]=self.keys[ids]
            self.c[h,b-1,m,:len(ids)]=(M-M[0])@D
        assert abs(sum(self.w)-1)<1.e-12
        from replay import ORD
        for (team,policy),t in ORD.loc[(ORD.version==ver)&(ORD.budget==8)&ORD.policy.isin(refs)].groupby(['team','policy']):
            self.orders[policy,team]=t[['left','right']].to_numpy()
        self.nu=data['product'].unique()
        self.weights=np.zeros(46)
        self.weights[self.nu]=1.
    def score(self,y):
        loss=np.zeros((3,8,1))
        for j,n in enumerate(self.size):
            v=self.c[:,:,j,:n]@y
            t=y[self.Q[j,:n]]
            choice=v>=v.max(axis=-1,keepdims=True)-1.e-7
            loss[:,:,0]+=self.w[j]*((t.max()-t)*choice).sum(axis=-1)/choice.sum(axis=-1)
        return loss

def main(args):
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    root=args.project.resolve()
    os.chdir(root)
    sys.path.insert(0,str(root/'scripts'))
    from paired_uncertainty import threshold,direct
    from threadpoolctl import threadpool_limits
    vals=X.drop_duplicates('product').sort_values('product').set_index('product')[['source','variant','log10']]
    y=vals.log10.to_numpy(copy=True)
    records=[]
    with threadpool_limits(1):
        for ver in ['drop_mixed','drop_Ly']:
            r=Panel(ver)
            print(ver,r.score(y).mean(axis=1).ravel(),flush=True)
            direct(r,K,y)
            for cost in (0,2):
                for strict in [False,True]:
                    for radius in [.0102,.013,.016,.022]:
                        try:info,delta=threshold(r,y,(1,2),radius,strict,r.weights,cost)
                        except RuntimeError as e:
                            if 'infeasible' not in str(e).lower():raise
                            continue
                        break
                    else:raise RuntimeError('Infeasible within the specified grid')
                    info['pool']=ver
                    print(info,flush=True)
                    if strict:
                        info['cholesky_error']=direct(r,K,y+delta)
                        vals[ver+'_cost'+str(cost)]=delta
                        vals.to_csv(out/'witness.csv',index=True,float_format='%.17g',lineterminator='\n')
                    records.append(info)
                    pd.DataFrame(records).to_csv(out/'thresholds.csv',index=False,float_format='%.17g',lineterminator='\n')
if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('project',type=Path)
    p.add_argument('--out',type=Path,default=P.parent/'results')
    main(p.parse_args())
