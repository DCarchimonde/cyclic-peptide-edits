"""Post hoc random-purchase controls. No structures or model training are used.

Every k-subset has unit mass. The second law conditions this lottery on
zero singleton intersections with menus. It does not choose menus uniformly.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from decimal import Decimal
from hashlib import sha256
from itertools import combinations
from math import ceil, comb, lcm, prod, sqrt
from pathlib import Path
import json
import numpy as np
import pandas as pd
from direct_guarantee import protected
from budget_joint import probs

ARCH=Path(__file__).resolve().parents[1]/'results/value/formula'
YHASH='9f7ea57a2727fcebd21ecd82899f903256d6a68c195516733cce9a155b49619f'
# Archive scores are multiples of 10^-9. A common denominator distributes
# weight across six sources, their menus and the possible prior maximizers.
P=6*lcm(1,2,5,6)*lcm(1,2,3)
UNIT=10**9
D=P*UNIT
ONE=(1,0,0,0,0,1,0)
EMPTY=(0,)*7
LAWS=('all','no_singletons')
CONTROLS=('safe','exposure','complete')


def digest(path):
    return sha256(path.read_bytes().replace(b'\r\n',b'\n')).hexdigest()


def load(a):
    lock=json.loads((a.archive/'frozen/lock.json').read_text())
    for name in ('plans','manifest'):
        assert digest(a.archive/'frozen'/(name+'.csv'))==lock[name]
    assert digest(a.outcomes)==YHASH
    f=pd.read_csv(a.archive/'frozen/manifest.csv',float_precision='round_trip')
    scores=pd.read_csv(a.outcomes,dtype=str)
    f=f.merge(scores,on='pair_id',validate='1:1')
    assert len(f)==40 and f.group_id.nunique()==16 and f.source.nunique()==6
    assert f.groupby('group_id').source.nunique().max()==1
    assert set(f.groupby('group_id').size())=={2,3}
    assert set(f.groupby('source').group_id.nunique())=={1,2,5,6}
    scaled=[Decimal(y)*UNIT for y in f.y]
    assert all(int(v)==v for v in scaled)
    f['tick']=list(map(int,scaled))
    f['y']=f.y.astype(float)
    plans=pd.read_csv(a.archive/'frozen/plans.csv',keep_default_na=False)
    curves=pd.read_csv(a.archive/'results/curves.csv')
    keys=['scope','ordering','prior','radius','policy','budget','cost','n']
    c=plans.merge(curves,how='inner',on=keys,validate='1:1')
    assert len(c)==len(curves)==len(plans)==5688
    return f,c[c.ordering=='forward']


def outcomes(g,source_menus,prior,radius):
    """Enumerate a menu, applying the frozen update to the revealed entries only."""
    y=g.y.to_numpy()
    v=[int(x) for x in g.tick]
    best=max(v)
    p=probs(g[prior].to_numpy())
    chosen=np.flatnonzero(p>0)
    shares=P//(6*source_menus)
    assert shares%len(chosen)==0
    row={}
    for n in range(len(g)+1):
        for subset in combinations(range(len(g)),n):
            observed=np.full_like(y,np.nan)
            observed[list(subset)]=y[list(subset)]
            updated,_=protected(p,observed,radius)
            mass=[int(round(x*shares)) for x in updated]
            assert sum(mass)==shares and max(abs(updated-np.array(mass)/shares))<1.e-12
            loss=sum(m*(best-x) for m,x in zip(mass,v))
            hit=sum(m for m,x in zip(mass,v) if best-x<=100)
            # Independently route each winning prior atom at radius zero.
            if radius==0.:
                new=[max(v[j] for j in subset) if i in subset else v[i] for i in chosen]
                assert loss==sum(best-z for z in new)*(shares//len(chosen))
                assert hit==sum(best-z<=100 for z in new)*(shares//len(chosen))
            key=frozenset(g.pair_id.iloc[list(subset)])
            row[key]=(loss,hit)
    assert all(loss<=row[frozenset()][0] for loss,_ in row.values())
    return row


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def combine(a,b):
    # Counts, regret, hit, squared regret, squared hit, zero gain, singleton reads.
    n,r,h,q,t,u,s=a
    m,R,H,Q,T,U,S=b
    return (n*m,r*m+n*R,h*m+n*H,q*m+n*Q+2*r*R,t*m+n*T+2*h*H,u*U,s*m+n*S)


def moment_step(state,tab,law):
    new=defaultdict(lambda:EMPTY)
    baseline=tab[frozenset()][0]
    for subset,(r,h) in tab.items():
        k=len(subset)
        if k==1 and law=='no_singletons':continue
        z=(1,r,h,r*r,h*h,int(r==baseline),int(k==1))
        for used,old in state.items():
            new[used+k]=add(new[used+k],combine(old,z))
    return dict(new)


def moments(tables,law):
    state={0:ONE}
    for tab in tables:state=moment_step(state,tab,law)
    return state


def stats(z,initial):
    n,r,h,q,t,u,s=z
    return dict(sets=n,baseline=initial/D,regret=r/(D*n),hit=h/(P*n),
                gain=(n*initial-r)/(D*n),strict_improvement=(n-u)/n,
                allocation_sd_regret=sqrt(n*q-r*r)/(D*n),
                allocation_sd_hit=sqrt(n*t-h*h)/(P*n),mean_singletons=s/n)


def histogram(tables,law,cap):
    """Count allocations with a given total loss. No discretization of the outcomes."""
    state={0:Counter({0:1})}
    for tab in tables:
        outcomes_per_cost=Counter((len(s),r) for s,(r,_) in tab.items()
                                  if law=='all' or len(s)!=1)
        new=defaultdict(Counter)
        for k,prev in state.items():
            for (cost,delta),ways in outcomes_per_cost.items():
                if k+cost>cap:continue
                current=new[k+cost]
                for before,n in prev.items():current[before+delta]+=ways*n
        state=new
    return state


def product_hist(distributions):
    state=Counter({0:1})
    for histogram in distributions:
        result=Counter()
        for r,n in state.items():
            for d,m in histogram.items():result[r+d]+=m*n
        state=result
    return state


def match(z,hist,plan,initial):
    n,r,h,q,_,_,_=z
    assert sum(hist.values())==n
    assert sum(i*w for i,w in hist.items())==r
    assert sum(i*i*w for i,w in hist.items())==q
    old,hit=plan
    wins=sum(w for i,w in hist.items() if i<old)
    ties=hist[old]
    return {**stats(z,initial), 'plan_regret':old/D,'plan_hit':hit/P,
            'plan_gain':(initial-old)/D,'random_minus_plan_regret':(r-n*old)/(D*n),
            'plan_minus_random_hit':(n*hit-h)/(P*n),'random_better_sets':wins,
            'tied_sets':ties,'random_better':wins/n,'tied':ties/n,
            'random_worse':(n-wins-ties)/n}


def verify_independent(tables,allmom,sparsemom):
    """Check every pooled mean under uniform selection by direct marginal counting."""
    sizes=[int(len(g).bit_length()-1) for g in tables]
    n=sum(sizes)
    for k in range(n+1):
        total=[0,0]
        for m,tab in zip(sizes,tables):
            for s,(r,h) in tab.items():
                cnt=comb(n-m,k-len(s)) if 0<=k-len(s)<=n-m else 0
                total[0]+=cnt*r
                total[1]+=cnt*h
        z=allmom[k]
        assert z[0]==comb(n,k) and z[1:3]==tuple(total)
        # Integer inclusion-exclusion over subsets of forbidden singleton menus.
        a,b=sizes.count(2),sizes.count(3)
        cnt=0
        for i in range(a+1):
            for j in range(b+1):
                if k>=i+j:
                    cnt+=(-1)**(i+j)*comb(a,i)*comb(b,j)*2**i*3**j*comb(n-2*i-3*j,k-i-j)
        assert cnt==sparsemom.get(k,EMPTY)[0]


def archived(frame,tabs):
    out=[0,0]
    for r in frame.itertuples():
        selected=frozenset(r.bought.split())
        assert len(selected)==r.cost
        relevant=tabs if r.scope=='pooled' else {r.scope:tabs[r.scope]}
        values=[]
        for group in relevant.values():
            for table in group:
                all_items=max(table,key=len)
                values.append(table[all_items&selected])
        y,h=map(sum,zip(*values))
        scale=6/len(relevant)
        assert max(abs(r.regret-scale*y/D),abs(r.hit-scale*h/P))<1.e-12
        out[0]+=y
        out[1]+=h
    return tuple(out)


def run(a):
    x,z=load(a)
    curves=[];results=[];included=0
    for prior in ('kernel','flat'):
        for e in (0.,.01,.05):
            tabs={s:[outcomes(q,g.group_id.nunique(),prior,e) for _,q in g.groupby('group_id')]
                  for s,g in x.groupby('source')}
            tables=sum(tabs.values(),[])
            initial=sum(tab[frozenset()][0] for tab in tables)
            scores=z[(z.prior==prior)&(z.radius==e)]
            pooled=scores[(scores.scope=='pooled')&(scores.budget==10)]
            sources=scores[scores.scope.isin(tabs)&(scores.budget==np.maximum(2,np.ceil(scores.n/4)))]
            assert len(pooled)==3 and len(sources)==18
            moments_by_law={law:moments(tables,law) for law in LAWS}
            verify_independent(tables,*moments_by_law.values())
            for law in LAWS:
                pool=moments_by_law[law]
                for k,z0 in sorted(pool.items()):
                    curves.append(dict(prior=prior,radius=e,law=law,k=k,**stats(z0,initial)))
                local={s:moments(q,law) for s,q in tabs.items()}
                pools=histogram(tables,law,10)
                locals_hist={s:histogram(q,law,max(2,ceil(len(x[x.source==s])/4))) for s,q in tabs.items()}
                for scope,df in [('local',sources),('pooled',pooled)]:
                    for policy in CONTROLS:
                        query=df[df.policy==policy].sort_values('scope')
                        plan=archived(query,tabs)
                        cap=int(query.budget.sum())
                        spend=int(query.cost.sum())
                        for basis,field in [('actual','cost'),('cap','budget')]:
                            k=int(query[field].sum())
                            if scope=='pooled':
                                dist=pools[k];moment=pool[k]
                            else:
                                moment=ONE;parts=[]
                                for row in query.itertuples():
                                    j=getattr(row,field)
                                    moment=combine(moment,local[row.scope][j])
                                    parts.append(locals_hist[row.scope][j])
                                dist=product_hist(parts)
                            allocation=' '.join(str(q) for q in query[field])
                            results.append(dict(scope=scope,prior=prior,radius=e,policy=policy,
                               basis=basis,law=law,cap=cap,spent=spend,random_k=k,allocation=allocation,
                               **match(moment,dist,plan,initial)))
                            included+=1
    c=pd.DataFrame(curves);r=pd.DataFrame(results)
    assert len(c)==486 and len(r)==included==144
    assert r[r.basis=='actual'].spent.eq(r[r.basis=='actual'].random_k).all()
    m=r.query('prior=="kernel" and radius==0 and basis=="actual"')
    print(m[['scope','policy','law','spent','sets','regret','hit','gain','plan_regret','random_better','tied']].to_string(index=False))
    a.out.mkdir(parents=True,exist_ok=True)
    for name,t in [('pooled_curves',c),('comparisons',r),('primary',m)]:
        t.to_csv(a.out/(name+'.csv'),index=False,float_format='%.14g',lineterminator='\n')
    audit=dict(scores_sha256=YHASH,manifest_sha256=digest(a.archive/'frozen/manifest.csv'),
               assignment_sha256=digest(a.archive/'frozen/plans.csv'),probability_denominator=P,
               loss_denominator=D,pooled_uniform_marginal_checks=246,
               singleton_exclusion_count_checks=246,loss_histogram_checks=included,
               tie_rule='archived 1e-7 for scores, exact integer comparison for plan losses')
    (a.out/'checks.json').write_text(json.dumps(audit,indent=2)+'\n')


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--archive',type=Path,default=ARCH)
    p.add_argument('--outcomes',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    if not __debug__:raise RuntimeError('Enable assertions')
    run(p.parse_args())
