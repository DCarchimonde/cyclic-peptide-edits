"""Exact component knapsack and prior-preserving partial reads on the two development reports."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import math
import numpy as np
import pandas as pd
from rdkit import rdBase
from scipy.special import ndtr
from threadpoolctl import threadpool_limits
import batch_scale as B


def dispersion(d,k):
    y=B.observed(d)
    edges=np.array([j for j in B.L.menus(d) if len(j)==2])
    i,j=edges.T
    scale=np.sqrt(np.mean((y[i]-y[j])**2/(k[i,i]+k[j,j]-2*k[i,j]+.25)))
    assert scale>0 and np.isfinite(scale)
    return scale,len(edges)


def positive(s,k,sigma):
    mu=s[None,:]-s[:,None]
    a=k.diagonal()
    sd=sigma*np.sqrt(a[None,:]+a[:,None]-2*k+.25)
    z=mu/sd
    value=sd*np.exp(-.5*z**2)/np.sqrt(2*np.pi)+mu*ndtr(z)
    np.fill_diagonal(value,0.)
    assert (value>=0).all()
    np.testing.assert_allclose(value-value.T,mu,rtol=0.,atol=1e-12)
    return value


def local_rows(sets,groups,p,score,k,sigma):
    """Compute individual products' terms before any summation for exact dyadic arithmetic."""
    blocks=[]
    max_den=1
    for block in B.components([frozenset(g) for g in sets]):
        ids=block[-1][1]
        domain=sorted(set().union(*(sets[i] for i in ids)))
        terms={}
        for a in ids:
            j=groups[a]
            value=positive(score[j],k[np.ix_(j,j)],sigma)
            terms[a]=[(p[j[t]],row) for t,row in enumerate(value)]
        local=[]
        for size in range(len(domain)+1):
            for products in combinations(domain,size):
                resolved=0
                contributions=[]
                for a in ids:
                    index=[i for i,v in enumerate(sets[a]) if v in products]
                    resolved+=int(len(index)==len(sets[a]))
                    for i in index:
                        prob,values=terms[a][i]
                        num,den=float(prob*max(values[j] for j in index)).as_integer_ratio()
                        max_den=max(max_den,den)
                        contributions.append((num,den))
                local.append((products,resolved,contributions))
        blocks.append(local)
    # Every denominator is a power of two. The common scaling is exact.
    rows=[[(v,c,sum(num*(max_den//den) for num,den in terms)) for v,c,terms in b] for b in blocks]
    return rows,max_den


def maximize(rows,n,budgets):
    """Integer multiple-choice knapsack with one selected product subset per component."""
    top=int(budgets[-1])
    dp=[0]*(top+1)
    selected=[]
    for block in rows:
        # Within a given cost one dominant choice suffices.
        moves={}
        for products,count,units in block:
            cost=len(products)
            merit=(units*(n+1)+count)*(top+1)-cost
            if cost not in moves or merit>moves[cost][0]:
                moves[cost]=(merit,products)
        nxt=dp.copy()
        take=bytearray(top+1)
        for cost,(merit,products) in moves.items():
            if not cost:continue
            for b in range(cost,top+1):
                candidate=dp[b-cost]+merit
                if candidate>nxt[b]:
                    nxt[b]=candidate
                    take[b]=cost
        selected.append((moves,take))
        dp=nxt
    out=np.zeros((1,len(budgets),top),bool)
    objective=[]
    for i,b in enumerate(map(int,budgets)):
        rem=b
        for moves,take in reversed(selected):
            cost=take[rem]
            products=moves[cost][1]
            out[0,i,list(products)]=True
            rem-=cost
        assert b-rem==out[0,i].sum()
        score=(dp[b]+b-rem)//(top+1)
        objective.append(divmod(score,n+1))
    return out,objective


def independent_value(rows,budgets):
    """Exact expenditure recurrence over all subsets. Compare the optimum at each cap."""
    dp=[0]
    for block in rows:
        new=[-1]*(len(dp)+max(len(m) for m,t,x in block))
        for m,t,x in block:
            size=len(m)
            for j,u in enumerate(dp):
                if u+x>new[j+size]:new[j+size]=u+x
        assert min(new)>=0
        dp=new
    return [max(dp[:b+1]) for b in budgets]


def panels(d,q,k,sigma,seed):
    # Construct all orders from donor responses and target structure alone.
    packet=B.freeze(d,q,seed)
    groups,p,tied,plans,costs,caps,info=packet
    score=B.prior(d,B.observed(d),q)
    products=sorted(q.variant_id.unique())
    key={v:i for i,v in enumerate(products)}
    sets=[tuple(key[v] for v in q.variant_id.values[j]) for j in groups]
    # Keep the option-to-product order inside a menu, even under a component permutation.
    blocks,den=local_rows(sets,groups,p,score,k,sigma)
    chosen,opt=maximize(blocks,len(groups),caps)
    independent=independent_value(blocks,caps)
    assert [t[0] for t in opt]==independent
    for b in range(len(caps)):
        raw=count=0
        for block in blocks:
            local={v for v in block[-1][0] if chosen[0,b,v]}
            _,c,x=next(row for row in block if set(row[0])==local)
            raw+=x
            count+=c
        assert (raw,count)==opt[b]
    bound=np.array([value/den/len(groups) for value,count in opt])
    assert (np.diff(bound)>=0).all()
    audit=dict(scale=float(sigma),components=len(blocks),local_subsets=sum(map(len,blocks)),
               largest_component=max(len(b[-1][0]) for b in blocks),integer_denominator=str(den),
               exact_cost_optimum_matched=True,closure_matched=True)
    return packet,products,sets,chosen,bound,audit


def decode(mask,sets,groups,p,y,protocol):
    """Evaluate direct utility and verify a per-menu identity for every draw."""
    n=len(sets)
    shape=mask.shape[:2]
    loss,hit0=B.regret(groups,y,p)
    residual=np.zeros(shape)
    observed_gain=np.zeros(shape)
    protocol_loss=np.zeros(shape)
    hits=np.zeros(shape)
    complete=np.zeros(shape)
    partial=np.zeros(shape)
    full_only=np.zeros(shape)
    improved=np.zeros(shape)
    worst=0.
    _,ix,count=np.unique(protocol,return_inverse=True,return_counts=True)
    for a,(s,g) in enumerate(zip(sets,groups,strict=True)):
        m=mask[:,:,s]
        true=y[g]
        old=p[g]
        top=true.max()
        paid=np.where(m,true,-np.inf).max(axis=2)
        paid[~m.any(axis=2)]=0.
        mass=m@old
        expected=(~m)@(old*true)+mass*paid
        regret=top-expected
        # Alternate calculation as a sum of nonnegative terms.
        gain=(np.where(m,paid[:,:,None]-true,0.)@old)
        worst=max(worst,float(np.max(regret-loss[a])))
        assert gain.min()>=-1e-12 and np.max(abs(loss[a]-regret-gain))<1e-11
        done=m.all(axis=2)
        assert np.max(abs(np.where(done,regret,0.)))<1e-11
        hits+=(~m)@(old*(top-true<=B.TOL))+mass*(top-paid<=B.TOL)*(m.any(axis=2))
        residual+=regret
        protocol_loss+=regret/count[ix[a]]/len(count)
        observed_gain+=gain
        improved+=gain>1e-12
        partial+=(~done)&(gain>1e-12)
        full_only+=(~done)*loss[a]
        complete+=done
    assert worst<1e-11 and (residual<=full_only+1e-9).all()
    def mean(v):
        return v.mean(axis=0)
    return dict(spent=mean(mask.sum(axis=2)),menus_resolved=mean(complete),
                menus_improved=mean(improved),partial_improvements=mean(partial),
                regret=mean(residual)/n,regret_full_only=mean(full_only)/n,
                gain=mean(observed_gain)/n,fraction_recovered=mean(observed_gain)/loss.sum(),
                regret_protocol=mean(protocol_loss),hit=mean(hits)/n),worst


def score(q,packet):
    base,products,sets,chosen,bound,audit=packet
    groups,p,_,plans,costs,caps,_=base
    y=B.observed(q)
    protocol=[q.protocol_id.iloc[g[0]] for g in groups]
    source=q.source.iat[0]
    curves=[]
    ids=[]
    worst=0.
    tests=0
    for method in ['partial_bound',*plans]:
        if method=='partial_bound':
            mask=chosen
        else:
            plan=plans[method]
            mask=np.zeros((*plan.shape[:2],len(products)),bool)
            for a,s in enumerate(sets):
                for v in s:mask[:,:,v]|=plan[:,:,a]
            assert np.array_equal(mask.sum(axis=2),costs[method])
        metrics,err=decode(mask,sets,groups,p,y,protocol)
        if method!='partial_bound':
            np.testing.assert_allclose(metrics['menus_resolved'],plan.sum(axis=2).mean(axis=0))
        worst=max(worst,err)
        tests+=len(mask)*len(groups)*len(caps)
        for i,(a,b) in enumerate(B.FRACTIONS):
            budget=f'{a}/{b}'
            curves.append(dict(source=source,policy=method,budget=budget,cap=caps[i],
                          **{key:z[i] for key,z in metrics.items()},repeats=len(mask)))
            if method=='partial_bound':
                ids.append(dict(source=source,budget=budget,cap=int(caps[i]),mean_bound=float(bound[i]),
                           products=[products[v] for v in np.flatnonzero(chosen[0,i])]))
    audit.update(menu_decisions_checked=tests,max_pointwise_harm=worst)
    return curves,ids,audit


def run(out):
    data=B.data()
    by={s:z.reset_index(drop=True) for s,z in data.groupby('source')}
    assert not any(B.L.separation(*by.values()).values())
    k={s:B.L.base.design_matrix(d[B.L.STRUCTURE]) for s,d in by.items()}
    locked={}
    for i,(s,q) in enumerate(by.items()):
        donor,=set(by)-{s}
        sigma,n=dispersion(by[donor],k[donor])
        locked[s]=panels(by[donor],q,k[s],sigma,B.SEED+i)
        locked[s][-1].update(donor=donor,donor_binary_menus=n)
    rows=[]
    audit={}
    purchases=[]
    for s,q in by.items():
        z,items,check=score(q,locked[s])
        rows.extend(z)
        purchases.extend(items)
        audit[s]=check
    out.mkdir(exist_ok=True,parents=True)
    f=pd.DataFrame(rows)
    f.to_csv(out/'partial_curves.csv',float_format='%.12g',lineterminator='\n',index=False)
    (out/'partial_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    (out/'partial_orders.json').write_text(json.dumps(purchases,separators=(',',':'))+'\n')
    print(f[f.policy=='partial_bound'].to_string(index=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',required=True,type=Path)
    args=parser.parse_args()
    if not __debug__:raise RuntimeError('enable assertions')
    with rdBase.BlockLogs(),threadpool_limits(1):
        run(args.out)
