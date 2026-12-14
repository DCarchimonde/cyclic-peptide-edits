"""Finite rank-flow and static LPs for small general choice systems.
Prices and cap are positive integers. Requires scipy and numpy.
"""
from itertools import permutations, combinations
from fractions import Fraction
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog

def solve(groups, prices, cap, sequential=True):
    """Return numerical optimum and dimensions. Use zero-based product IDs."""
    n=len(prices)
    assert all(isinstance(c,int) and c>0 for c in prices) and cap>0
    v=tuple(range(n))
    groups=[tuple(sorted(set(g))) for g in groups]
    assert groups and all(len(g)>=2 and set(g)<=set(v) for g in groups)
    entries=[]
    if sequential:
        # f(h,i): probability of reaching the sorted history h and choosing i.
        # A full rank order compatible with h is implicit. Reaching h can only
        # involve comparisons within h, so the probability is well-defined.
        histories=[()]
        index={():0}
        col={}
        for h in histories:
            spend=sum(prices[i] for i in h)
            col[h,-1]=len(col)
            entries.append((index[h],col[h,-1],1))
            for i in v:
                if i in h or spend+prices[i]>cap:
                    continue
                col[h,i]=len(col)
                entries.append((index[h],col[h,i],1))
                for pos in range(len(h)+1):
                    child=h[:pos]+(i,)+h[pos:]
                    if child not in index:
                        index[child]=len(histories)
                        histories.append(child)
                    entries.append((index[child],col[h,i],-1))
        nc=len(col)+1
        nr=len(histories)
    else:
        panels=[s for k in range(n+1) for s in combinations(v,k)
                if sum(prices[j] for j in s)<=cap]
        entries=[(0,j,1) for j,s in enumerate(panels)]
        nr=1
        nc=len(panels)+1
    def sparse(q,nrows):
        rows,cols,values=zip(*q)
        return coo_matrix((values,(rows,cols)),shape=(nrows,nc)).tocsr()
    eq=sparse(entries,nr)
    rhs=np.zeros(nr)
    rhs[0]=1
    constraints=set()
    if sequential:
        for order in permutations(v):
            # For each selected subset there is exactly one compatible sorted
            # history. The stopping probabilities on this order sum to one.
            terminal=[(set(h),col[h,-1]) for k in range(n+1)
                      for h in combinations(order,k) if h in index]
            for m in groups:
                top=max(m,key=order.index)
                for i in m:
                    if i!=top:
                        constraints.add(tuple(j for h,j in terminal if top in h and i in h))
    else:
        for m in groups:
            for a,b in combinations(m,2):
                constraints.add(tuple(j for j,h in enumerate(panels) if a in h and b in h))
    entries=[]
    for row,choices in enumerate(sorted(constraints)):
        entries.append((row,nc-1,1))
        entries.extend((row,j,-1) for j in choices)
    iq=sparse(entries,len(constraints))
    objective=np.zeros(nc)
    objective[-1]=-1
    sol=linprog(objective,iq,np.zeros(iq.shape[0]),eq,rhs,bounds=(0,None),method='highs')
    if not sol.success:
        raise ValueError(sol.message)
    assert np.max(abs(eq@sol.x-rhs))<1e-7 and max(iq@sol.x)<1e-7
    return -sol.fun, nc,nr,iq.shape[0]

if __name__=='__main__':
    examples=[
        ('Lee',[(0,1,2,3,4)],[1]*5,4,Fraction(3,5)),
        ('Barlow',[(0,1,2),(0,3),(2,3)],[1]*4,2,Fraction(1,5)),
        ('Two binary choices',[(0,1),(2,3)],[1]*4,3,Fraction(1,2)),
        ('Disjoint binary and ternary',[(0,1),(2,3,4)],[1]*5,4,Fraction(3,5)),
        ('Unequal costs',[(0,1),(2,3),(3,4)],[1,2,1,1,2],5,None),
        ('Overlapping triples',[(0,1,2),(2,3,4)],[1]*5,3,None)]
    for label,g,c,k,answer in examples:
        s=solve(g,c,k,False)[0]
        a,cols,rows,tests=solve(g,c,k,True)
        print(f'{label}   static={s:.8f} sequential={a:.8f} variables={cols} flow_rows={rows} tests={tests}')
        assert a+1e-8>=s
        if answer is not None:
            assert max(abs(a-float(answer)),abs(s-float(answer)))<1e-8
