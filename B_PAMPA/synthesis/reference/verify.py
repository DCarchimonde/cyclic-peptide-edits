"""Independent checks of acquisitions, withheld labels, baseline projection and matched spends."""
import argparse
import itertools
from math import factorial
from pathlib import Path
import numpy as np
import pandas as pd
import json
from scipy.integrate import quad
from threadpoolctl import threadpool_limits

import replay as r


def quad_check():
    rng = np.random.default_rng(14211)
    err = []
    for n in range(2,6):
        for t in range(8):
            a,b=rng.normal(size=(2,n))
            if t==1: a.fill(0.)
            if t==2: b.fill(0.)
            if t==3: b[0]=b[1]
            knots = [(a[i]-a[j])/(b[j]-b[i]) for i,j in itertools.combinations(range(n),2)
                     if b[j]!=b[i]]
            exact = quad(lambda z:(max(a+b*z)-max(a))*np.exp(-z*z/2)/np.sqrt(2*np.pi),
                         -13.,13.,points=[z for z in knots if abs(z)<13],epsabs=1e-13,epsrel=1e-13)[0]
            err.append(abs(exact - r.gaussian_value(a,b)))
    assert max(err)<1e-11
    return max(err)


def paired(teams):
    # Exact enumeration for the descriptive team bootstrap only.
    cnt = np.array([np.diff((-1,)+z+(15,))-1 for z in itertools.combinations(range(15),7)])
    weights = np.array([factorial(8)/np.prod([factorial(n) for n in x])/8**8 for x in cnt])
    assert len(cnt)==6435 and abs(weights.sum()-1)<1e-12
    out=[]
    for price,t in teams.groupby('price'):
        z = t.pivot(index='team',columns='policy',values='regret')
        for right,left in [('joint_KG','joint_V'),('joint_KG','direct_KG'),('joint_V','direct_V'),
                           ('joint_KG','raw'),('joint_V','raw'),('reference_KG','raw')]:
            delta = (z[left]-z[right]).to_numpy()
            x=cnt@delta/8
            order=np.argsort(x)
            lo,hi=x[order][np.searchsorted(np.cumsum(weights[order]),[.025,.975])]
            out.append((price,left,right,delta.mean(),lo,hi,sum(delta<-1e-10),
                        sum(abs(delta)<=1e-10),sum(delta>1e-10)))
    return pd.DataFrame(out,columns='price left right difference p025 p975 left_lower tie right_lower'.split())


def main(path):
    checks={'quadrature_max_error':quad_check()}
    f,C=r.load()
    y=pd.read_csv(r.INP/'outcomes.csv').archival_log10.to_numpy()
    cells=pd.read_csv(path/'cells.csv').query("prior=='NH' and pool=='drop_mixed'")
    logs=pd.read_csv(path/'purchases.csv')
    idx=['team','price','cap','policy']
    paths=logs.groupby(idx).apply(lambda g:list(zip(g.left_id,g.right_id,g.bill)),include_groups=False).to_dict()
    by=cells.set_index(idx)
    verified = 0
    projection=[]
    out=[]
    for fold in r.folds(f,C,'drop_mixed','NH'):
        for m,z,w in fold.menus:
            projection.append(np.max(abs((fold.raw[m]-fold.raw[m][0])-(fold.mean[z]-fold.mean[z][0]))))
        for price,cap in itertools.product((1,2,3,4,8),range(2,17,2)):
            for access,rule in itertools.product(['reference','direct','joint'],['V','KG']):
                key=(fold.team,price,cap,access+'_'+rule)
                bought=paths.get(key,[])
                # Expose only rows charged on the archived path. Any different row reads NaN.
                mask={k for i,j,_ in bought for k in (i,j)}
                masked=np.array([v if label in mask else np.nan for v,label in zip(y,fold.keys)])
                buyer=r.Reader(fold,cap,price,access,masked)
                plan=r.sequence(fold,access,rule,cap,price,buyer.buy,buyer.check)
                actual=[(fold.keys[x[4].a],fold.keys[x[4].b],x[4].bill) for x in plan[:-1]]
                assert actual==bought
                loss,hit=r.evaluate(fold,plan[-1][0],y)
                assert abs(loss-by.loc[key,'regret'])<1e-10 and abs(hit-by.loc[key,'hit'])<1e-10
                verified+=1
            if price==1:
                spend=int(min(by.loc[fold.team,1,cap,'direct_'+key]['spend'] for key in ['V','KG']))
                # Tighten from the lower spend until both rules spend the cap.
                while True:
                    results=[]
                    for method in ['V','KG']:
                        rd=r.Reader(fold,spend,1,'direct',y)
                        tr=r.sequence(fold,'direct',method,spend,1,rd.buy,rd.check)
                        loss,_=r.evaluate(fold,tr[-1][0],y)
                        results.extend([rd.spent,loss])
                    if results[0]==results[2]==spend:
                        break
                    spend-=1
                    assert spend >= 2
                out.append((fold.team,cap,*results))
    checks['projection_max_contrast_difference']=float(max(projection))
    assert max(projection)<1e-10 and verified==1920
    checks['masked_paths_replayed']=verified
    matched=pd.DataFrame(out,columns='team cap V_count V_regret KG_count KG_regret'.split())
    assert (matched.V_count==matched.KG_count).all()
    checks['match_count_mean']=matched.V_count.mean()
    checks['matched_regret_V']=matched.V_regret.mean()
    checks['matched_regret_KG']=matched.KG_regret.mean()
    print(checks)
    matched.to_csv(path/'equal_spend.csv',index=False,float_format='%.13g',lineterminator='\n')
    paired(pd.read_csv(path/'teams.csv').query("prior=='NH' and pool=='drop_mixed'")).to_csv(
        path/'paired.csv',index=False,float_format='%.13g',lineterminator='\n')
    (path/'checks.json').write_text(json.dumps(checks,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out', type=Path,required=True)
    with threadpool_limits(1):
        main(p.parse_args().out)
