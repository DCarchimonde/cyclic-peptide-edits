"""Summaries at fixed fitted policies, all tested conditions, no resampling of raw labels."""
from run import *
import pandas as pd
def ci(x,clu):
    v=np.unique(clu,return_inverse=True)[1]
    n=max(v)+1;f=np.bincount(v,weights=x);m=np.bincount(v)
    rng=np.random.default_rng(187)
    vals=[]
    for _ in range(50):
        j=rng.integers(n,size=(200,n))
        vals.extend(f[j].sum(1)/m[j].sum(1))
    keep=(x.sum()-f)/(len(v)-m)
    lo,hi=np.quantile(vals,[.025,.975])
    return dict(lo=lo,hi=hi,drop_min=keep.min(),drop_max=keep.max())
def summarize(f):
    cases=pd.read_csv(f/'cases.csv',dtype={'path':str},keep_default_na=False)
    cert=pd.read_csv(f/'certificates.csv')
    targets=pd.read_csv(f/'targets.csv')
    comp=[];arms=[];stresset=[]
    for (s,k),v in cases.groupby(['src','k']):
        sub=targets[targets.src==s].sort_values('target')
        a=v.pivot(index='target',columns='arm',values='regret');b=v.pivot(index='target',columns='arm',values='hit')
        path=v.pivot(index='target',columns='arm',values='path')
        h=sub.block.to_numpy();nz=sub.constant.to_numpy()==0
        for arm in a.columns:
            arms.append(dict(src=s,k=k,arm=arm,n=len(a),initial=sub.initial.mean(),loss=a[arm].mean(),nonconstant=a[arm][nz].mean(),
                             hit=b[arm].mean(),hit_nonconstant=b[arm][nz].mean()))
        for arm in ['guard','tree','greedy','smooth','gauss','forest']:
            for base in a.columns:
                if base==arm:continue
                d=(a[arm]-a[base]).to_numpy()
                changed=sum(set(x.split('.'))!=set(y.split('.')) for x,y in zip(path[arm],path[base])) if base!='random' else ''
                comp.append(dict(src=s,k=k,arm=arm,base=base,diff=d.mean(),**ci(d,h),
                       gain=(d< -1e-8).sum(),harm=(d>1e-8).sum(),tie=(np.abs(d)<=1e-8).sum(),sets_changed=changed))
            if arm in ('guard','tree'):
                t=cert[(cert.src==s)&(cert.k==k)&(cert.arm==arm)]
                stresset.append(dict(src=s,k=k,arm=arm,nominal=t.nominal.mean(),support=t.in_support.mean(),
                              nominal_pos=(t.nominal>1e-8).sum(),support_pos=(t.in_support>1e-8).sum(),
                              support_neg=(t.in_support< -1e-8).sum(),wider=t.wider.mean(),
                              wider_pos=(t.wider>1e-8).sum(),observed=a.greedy.mean()-a[arm].mean()))
    write(f/'summary.csv',arms);write(f/'comparisons.csv',comp);write(f/'stress.csv',stresset)
if __name__=='__main__':summarize(Path(sys.argv[1]))
