"""Independent finite-game checks of src/design.py. Uses synthetic score tables only."""
from itertools import product, combinations
from pathlib import Path
from collections import Counter, defaultdict
import sys, json, hashlib
import numpy as np
from scipy.optimize import linprog
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'src'))
import design as d
from verify import STATES

counts=Counter()
errors=defaultdict(float)
seed=89841
rng=np.random.default_rng(seed)
def near(a,b,tag):
    e=float(np.max(np.abs(np.array(a)-np.array(b))))
    errors[tag]=max(errors[tag],e)
    if not e<1e-8:raise ArithmeticError((a,b,tag,e))

def encode(groups):
    act=[];arr=[];v=[];loss=[]
    for x in groups:
        n=x.shape[1]
        a=[()]+[(0,)+q for k in range(1,n) for q in combinations(range(1,n),k)]
        r=x.max(axis=1)[:,None]-x
        # Independent row maxima, compared against the implemented residuals.
        ell=np.stack([np.max(x,axis=1)-np.max(x[:,q or (0,)],axis=1) for q in a])
        for q,row in zip(a,ell):
            near(d.residual(r,q),row,'residual')
        u=np.array([d.basis(d.residual(r,q)) for q in a])
        v.append(u[1]-u);loss.append(ell);act.append(a);arr.append(r)
    return act,arr,v,loss

def check_coin():
    a,r,v,loss=encode([np.array(STATES,dtype=float)])
    mix,cert=d.column_generation(a,v,[(1,)],1)
    near([dict((j[0],w) for w,j in mix).get(k,0) for k in [1,2,3]],[0,.5,.5],'coin_weights')
    near([cert['upper'],cert['bin_lower']],[1/6]*2,'coin_values')
    near(d.full(a,r,mix,1),[1/6,11/12,1/4,0],'coin_cdf')
    return dict(weights={('LA','LB','LC')[j[0]-1]:w for w,j in mix},
                value=cert['bin_lower'],upper=cert['upper'])

def enumerate_game(rows,h):
    # Pure feasible schedules by all loss vertices, primal maximization.
    corners=np.array(list(product([0,h] if h else [0],*([[1,3]]*(rows.shape[1]-1)))))
    M=rows@corners.T
    res=linprog([0]*len(M)+[-1],A_ub=np.c_[-M.T,np.ones(len(corners))],
                b_ub=np.zeros(len(corners)),A_eq=[[1]*len(M)+[0]],b_eq=[1],
                bounds=[(0,1)]*len(M)+[(None,None)],method='highs',
                options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
    assert res.success
    counts['payoff_cells']+=M.size
    return -res.fun,corners,M

def trial(groups,step,h):
    act,r,v,loss=encode(groups);G=len(groups)
    allQ=list(product(*(range(len(a)) for a in act)))
    spend=lambda j:sum(len(a[k]) for a,k in zip(act,j))
    schedules=[q for q in allQ if spend(q)==2*G]
    counts['games']+=1; counts['feasible_schedules']+=len(schedules)
    # Form empirical regret CDFs directly at all elementary knots.
    cuts=np.arange(6)*step
    vals=[]
    for ell in loss:
        emp=(ell[:,:,None]<=cuts).mean(axis=1)
        delta=emp-emp[1]
        vals.append(np.c_[delta[:,0],delta*step])
    rows=np.array([np.mean([x[k] for x,k in zip(vals,q)],axis=0) for q in schedules])
    # Each elementary interval is either inside one bin, or spans several
    # bins on which the CDF is constant with no additional breakpoints.
    grid=np.minimum(32,np.floor(cuts*8).astype(int))
    bins=sorted(set(grid))
    compact=np.column_stack([rows[:,0]]+[rows[:,1:][:,grid==k].sum(axis=1) for k in bins])
    # Direct coarsening via intersections with every implemented interval.
    L=np.maximum(d.BINS[None,:],cuts[:,None])
    U=np.minimum(np.r_[d.BINS[1:],np.inf][None,:],(cuts+step)[:,None])
    expected=np.c_[rows[:,0],rows[:,1:]@np.maximum(U-L,0)/step]
    near([d.costs(v,q) for q in schedules],expected,'basis')
    fine,_,_=enumerate_game(rows,h)
    coarse,corners,M=enumerate_game(compact,h)
    # Independent oracle queries for every extreme slope assignment.
    for k,c in enumerate(corners):
        beta=np.ones(34);beta[0]=c[0]
        for idx,b0 in enumerate(bins):
            b1=bins[idx+1] if idx+1<len(bins) else 33
            beta[1+b0:1+b1]=c[idx+1]
        plan,z=d.oracle(act,v,beta)
        near([z,M[schedules.index(plan),k]],[M[:,k].max()]*2,'oracle_all_vertices')
        counts['oracle_vertex_calls']+=1
    beta=rng.uniform(1,3,34);beta[0]=rng.uniform()
    for restrict in ['all','whole','pair']:
        for budget in [0,1,2*G,sum(len(a[-1]) for a in act),2*G+1]:
            allowed=[q for q in allQ if spend(q)==budget and
                     all(restrict=='all' or (restrict=='whole' and j in (0,len(a)-1)) or
                         (restrict=='pair' and len(a[j])==2) for j,a in zip(q,act))]
            plan,z=d.oracle(act,v,beta,restrict,budget)
            if allowed:
                assert plan in allowed
                near(z,max(sum(vv[j]@beta for vv,j in zip(v,q))/G for q in allowed),'oracle_restricted')
                counts['other_feasible_queries']+=1
            else:
                assert plan is None and np.isneginf(z)
                counts['infeasible_queries']+=1
    mixture,cert=d.column_generation(act,v,[(1,)*G],h)
    near(sum(w for w,_ in mixture),1,'simplex')
    assert all(q in schedules and w>0 for w,q in mixture)
    near([cert['upper'],cert['bin_lower']],[coarse,coarse],'master')
    irow=sum(w*rows[schedules.index(q)] for w,q in mixture)
    pos=np.maximum(0,irow[1:]);neg=np.maximum(0,-irow[1:])
    unbinned=pos.sum()-3*neg.sum()+h*min(irow[0],0)
    near(d.full(act,r,mixture,h),[unbinned,pos.sum(),neg.sum(),irow[0]],'full')
    cancellation=2*sum(min(pos[grid==j].sum(),neg[grid==j].sum()) for j in bins)
    near(coarse-unbinned,cancellation,'cancellation')
    assert max(0,unbinned)<=fine+1e-8 and fine<=coarse+1e-8
    if cancellation>1e-8:counts['positive_cancellation']+=1
    if coarse-fine>1e-8:counts['strict_coarse_upper_bound']+=1
    if unbinned < -1e-8:counts['fallback_required']+=1
    if sum(w>1e-8 for w,_ in mixture)>1:counts['mixed_optimizers_returned']+=1

def main():
    assert __debug__
    near(d.BINS,np.arange(33)/8,'bin_edges')
    coin=check_coin()
    for t in range(100):
        g=1+t%3
        sample=[]
        for j in range(g):
            n=int(rng.integers(3,5))
            x=rng.integers(0,7,size=(int(rng.integers(4,12)),n))
            sample.append(x[:,np.argsort(-x.mean(axis=0),kind='stable')])
        step=[1/32,1/16,1/8,1,2][t%5]
        for h in [0,1]:trial([x*step for x in sample],step,h)
    print(json.dumps(dict(seed=seed,synthetic_instances=100,atom_caps=[0,1],coin=coin,
         counts=dict(counts),maximum_absolute_errors=dict(errors),
         solver_sha256=hashlib.sha256(Path(d.__file__).read_bytes()).hexdigest()),sort_keys=True,indent=2))
if __name__=='__main__':
    with threadpool_limits(limits=1):main()
