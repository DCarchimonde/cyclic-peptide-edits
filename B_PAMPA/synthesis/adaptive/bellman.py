"""Optimal priced opening and one optional read for components of size <= 3."""
from itertools import combinations
from math import inf, exp, sqrt
import argparse
import numpy as np
import pandas as pd
from scipy.integrate import quad_vec
from run import (Path, PRICES, protected_marginal, pair_values, posterior, positive,
                 studies, evaluate, Study, rdBase, threadpool_limits, save)
COST=np.array(PRICES[1:])

def continuation(part,ij):
    """Return h(d), expected gain from reading k conditional on contrast d."""
    i,j=ij
    k,=set(range(3))-set(ij)
    c=part.cov
    m=part.mu
    var=c[j,j]+c[i,i]-2*c[i,j]
    mean=m[j]-m[i]
    cross=c[k,j]-c[k,i]-c[i,j]+c[i,i]
    residual=c[k,k]+c[i,i]-2*c[i,k]-cross**2/var
    assert residual>1.e-12
    slopes=cross/var
    offset=m[k]-m[i]-slopes*mean
    coeff=[]
    for g in part.groups:
        if k not in g.items:continue
        mass=g.p[list(g.items).index(k)]
        coeff.append((i in g.items,j in g.items,g.weight*(1-mass),g.weight*mass))
    def h(d):
        ans=0.
        for left,right,w1,w2 in coeff:
            best=(max(0.,d) if left else d) if right else 0.
            v=offset+slopes*d-best
            ans+=w1*positive(v,residual)+w2*positive(-v,residual)
        return ans
    return h,mean,sqrt(var),k

def solve(part,tol):
    # Every opening pair, including nonadjacent endpoints in a connected triple.
    a=pair_values(part.mu,part.cov)
    options=[((),None,np.zeros(len(COST)),np.zeros(len(COST)))]
    full=[]
    for ij in combinations(range(len(part.ids)),2):
        immediate=protected_marginal(part,{},ij,a)
        pair_net=immediate-2*COST
        if len(part.ids)==2:
            options.append((ij,None,pair_net,pair_net));continue
        h,mean,sd,k=continuation(part,ij)
        for d in [-1.25,0.,.37]:
            obs={ij[0]:0.,ij[1]:d}
            check=protected_marginal(part,obs,(k,),pair_values(*posterior(part,obs)))
            assert abs(h(d)-check)<1.e-9
        def integrand(z):
            bonus=h(mean+sd*z)
            return np.r_[bonus,np.maximum(0.,bonus-COST)]*(.3989422804014327*exp(-z*z/2))
        # Split at the observed ordering change and integrate the positive part.
        vals,error=quad_vec(integrand,-inf,inf,epsabs=tol,epsrel=tol,
                            points=[-mean/sd,0.,-1.,1.,-2.,2.,-4.,4.])
        assert error<tol
        full.append(immediate+vals[0])
        options.append((ij,(k,h),pair_net,pair_net+vals[1:]))
    if full:
        assert np.ptp(full)<1.e-8
        static_full=np.mean(full)-3*COST
        options.append((tuple(range(3)),None,static_full,static_full))
    def choose(index,j):
        offer=options if index==2 or not full else options[:-1]
        return max(offer,key=lambda x:round(float(x[index][j]),10))
    return [(choose(2,j),choose(3,j)) for j in range(len(COST))]

def optimize(st,tol):
    # No cross-component coupling. Exclude all larger components, report denominator.
    parts=[p for p in st.parts if len(p.ids)<=3]
    sub=Study(st.name,st.team,parts,[],st.answer)
    design=[solve(p,tol) for p in parts]
    rows=[];traces=[]
    for j,price in enumerate(COST):
        pred=[]
        for hidx,policy in enumerate(('fixed','optional')):
            score=0.; seen=[]; record=[];optional=0
            for part,plan in zip(parts,design):
                ij,func,static,dynamic=plan[j][hidx]
                score+=(static if hidx==0 else dynamic)[j]
                bought={i:st.answer[part.ids[i]] for i in ij}
                if hidx==1 and func is not None:
                    k,h=func
                    if h(bought[ij[1]]-bought[ij[0]])>price:
                        bought[k]=st.answer[part.ids[k]]
                        optional+=1
                seen.append(bought)
                if bought:
                    record.append([part.ids[i] for i in bought])
            pred.append(score)
            g=evaluate(sub,seen)
            cost=sum(map(len,seen))
            avg_loss=float((g.weight@g.loss)/len(g))
            tag=dict(study=st.name,price=price,policy=policy)
            rows.append(dict(**tag,groups=len(g),components=len(parts),products=sum(len(p.ids) for p in parts),
                opened=len(record),thirds=optional,reads=cost,prior=g.weight@g.prior/len(g),
                expected_net_improvement=score/len(g),loss=avg_loss,penalized_loss=avg_loss+price*cost/len(g)))
            traces.append(dict(**tag,orders=record))
        assert pred[1]>=pred[0]-1e-7
    return rows,traces

def main(out,macro,tol):
    import json
    out.mkdir(exist_ok=True,parents=True)
    rows=[];paths=[]
    for st in studies(macro):
        if st.team!='all':continue
        r,p=optimize(st,tol)
        rows.extend(r);paths.extend(p)
        save(out,'bellman',rows)
        print(st.name,pd.DataFrame(r).to_string(index=False),flush=True)
    (out/'bellman_orders.json').write_text(json.dumps(paths,separators=(',',':'))+'\n',encoding='utf-8')

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--macro',type=Path)
    parser.add_argument('--tol',type=float,default=1.e-8)
    opt=parser.parse_args()
    if not __debug__:raise SystemExit('Enable assertions')
    with rdBase.BlockLogs(),threadpool_limits(limits=1):
        main(opt.out,opt.macro,opt.tol)
