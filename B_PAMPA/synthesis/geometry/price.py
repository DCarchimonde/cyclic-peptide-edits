"""Retest the retrospective loss target with the stronger joint models.
The first acquisition and recommendation stay fixed. Vary only evaluation.
"""
import sys,argparse
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'reference'))
import replay as R

def run(out):
    f,C=R.load()
    truth=pd.read_csv(R.INP/'outcomes.csv').centered_ticks.to_numpy()/100.
    old=pd.read_csv(ROOT/'reference/results/cells.csv').query('pool=="drop_mixed" and prior=="NH" and price==1')
    rows=[];cases=[]
    for mode in ['V','KG']:
        for cap in range(2,17,2):
            worst=[]
            total=0
            for g in R.folds(f,C,'drop_mixed','NH'):
                reader=R.Reader(g,cap,1,'joint',truth)
                plan=R.sequence(g,'joint',mode,cap,1,reader.buy,reader.check)
                mu,unspent,nr,nt=plan[-1][:4]
                assert nr==0 and nt==cap-unspent
                total+=nt
                A=[]
                for comp in g.parts:
                    idx=np.array(comp)
                    signs=np.asarray(list(product((-1,1),repeat=len(idx))))
                    vals=np.zeros((len(signs),len(truth)))
                    vals[:,idx]=signs
                    pairs=[]
                    for q,z,w in g.menus:
                        if z[0] not in comp:continue
                        assert set(z)<=set(comp)
                        chosen=z[mu[z]>=max(mu[z])-1.e-7]
                        pairs.append((z,w,chosen))
                    A.append((pairs,vals))
                def calc(r,A=A):
                    loss=0.
                    for pairs,signs in A:
                        candidate=truth+r*signs
                        val=sum(w*(candidate[:,z].max(axis=1)-candidate[:,h].mean(axis=1)) for z,w,h in pairs)
                        loss+=max(val)
                    return loss
                sub=old[(old.policy=='joint_'+mode)&(old.cap==cap)&(old.team==g.team)]
                assert len(sub)==1 and abs(calc(0)-sub.regret.iloc[0])<1.e-10
                worst.append(calc)
            def scores(r):
                z=[fn(r) for fn in worst]
                return np.mean(z),(sum(z)-min(z))/7,max(z)
            if scores(0.)[1]>.02:threshold=None
            else:
                l,h=0.,.25
                assert scores(h)[1]>.02
                for _ in range(42):
                    mid=(l+h)/2
                    if scores(mid)[1]>.02:h=mid
                    else:l=mid
                threshold=l
            for r in (0,.005,.01,.02,.025,.03,.04,.05,.075):
                a,b,c=scores(r)
                rows.append(dict(mode=mode,cap=cap,items=total,repeat_radius=r,mean=a,omission=b,worst_team=c,
                                 qualifies=int(b<=.02),limit=threshold))
    out.mkdir(exist_ok=True,parents=True)
    data=pd.DataFrame(rows)
    data.to_csv(out/'price.csv',index=False,lineterminator='\n',float_format='%.12g')
    print(data[data.qualifies==1].sort_values(['items','omission']).groupby('repeat_radius').first().to_string())
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,required=True)
    with threadpool_limits(1):run(parser.parse_args().out)
