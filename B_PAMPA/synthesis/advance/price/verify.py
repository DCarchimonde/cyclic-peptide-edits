"""Cross-check the pooled optimum, randomized decisions and overlap example."""
from pathlib import Path
from itertools import product,combinations
from collections import Counter
import argparse,json
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from hedge import R,D,hedge,check_risk

HERE=Path(__file__).resolve().parent

def independent_score(g,choice):
    # Left-to-right adjacent paid differences, different from the anchor solve.
    C=g.cov.copy()
    for part in g.parts:
        paid=sorted(set(part).intersection(choice))
        for i,j in zip(paid,paid[1:]):
            vec=C[:,i]-C[:,j]
            C-=np.outer(vec,vec)/(vec[i]-vec[j])
    v=0.
    for _,z,w in g.menus:
        v+=w*np.mean([C[i,i]+C[j,j]-2*C[i,j] for i,j in combinations(z,2)])
    return int(round(v*1.e12))

def verify(out):
    f,C=R.load()
    profiles=[]
    n_local=0
    manifest=json.loads((HERE/'plans.json').read_text())
    for g in R.folds(f,C,'drop_mixed','NH'):
        best={}
        count=0
        for subsets in product(*(D.subsets(part) for part in g.parts)):
            ids=tuple(sorted(i for s in subsets for i in s))
            count+=1
            cost=len(ids)
            value=independent_score(g,ids)
            best[cost]=min(best.get(cost,10**20),value)
        profiles.append(list(best.items()))
        n_local+=count
        assert count==manifest['team_panels'][g.team]
        for b in manifest['plans']:
            paid=b['by_team'][g.team]
            assert independent_score(g,paid)==best[len(paid)]
    opt=[10**20]*43
    counts=0
    for comb in product(*profiles):
        n,v=map(sum,zip(*comb))
        counts+=1
        opt[n]=min(opt[n],v)
    for b in manifest['plans']:
        assert b['total_score']==min(opt[:b['budget']+1])
    print('Local panels',n_local,'cost profiles',counts)
    # An incomplete component with a nonzero benefit for every possible completion.
    # Two equally weighted groups AB and BC, where only AB is paid.
    A=np.array([[.5,.5,0],[.5,0,.5],[0,1,0],[0,.5,.5]])
    q0=A[1]
    q,bound,_=hedge(A,q0,np.array([True,True,False]),np.zeros(3),.05)
    assert np.allclose(q,[.25,.25,.5]) and abs(bound+.025)<1.e-10
    for v in np.linspace(-1.,1.,401):
        x=np.array([0.,0.,v])
        assert check_risk(A,q,x,.05)-check_risk(A,q0,x,.05)<=bound+1.e-8
    # Use exact worst values of all seven-team subsets independent of the
    # fast omission formula. Verify exposure on saved product probabilities.
    t=pd.read_csv(out/'teams.csv')
    u=pd.read_csv(out/'summary.csv')
    assert len(t)==5664 and len(u)==708 and max(t.hedge-t.baseline)<1e-8
    z=pd.read_csv(out/'choices.csv',keep_default_na=False,dtype=str)
    partial=Counter()
    for rec in z.to_dict('records'):
        b=np.fromstring(rec['baseline'],sep=' ')
        h=np.fromstring(rec['hedge'],sep=' ')
        active=np.array([int(i) in set(map(int,rec['paid'].split())) for i in rec['ids'].split()])
        assert np.allclose(b[~active],h[~active],rtol=0.,atol=1.e-9)
        assert abs(sum(b)-sum(h))<1.e-9 and min(h)>-1.e-9
        if not active.all() and np.max(abs(h-b))>1e-9:
            partial[(rec['team'],rec['r'],rec['mode'])]+=1
    print('Partial changes',partial)
    groups=t.groupby(['mode','cap','r'])
    for rec in u.to_dict('records'):
        d=groups.get_group((rec['mode'],rec['cap'],rec['r']))
        assert len(d)==8 and d.n.sum()==rec['products']
        for key in ['baseline','point','point0','hedge']:
            worst=max(sum(c)/7 for c in combinations(d[key],7))
            assert abs(worst-rec[key+'_omit'])<1.e-9
    print('Checked',len(u),'team-aggregated comparisons.')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,default=HERE/'results')
    with threadpool_limits(1):
        verify(p.parse_args().out)
