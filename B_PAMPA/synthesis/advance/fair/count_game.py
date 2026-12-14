"""Count-flow LP for a unit-cost budget. Small tests also solve the full subset game."""
import argparse
from itertools import combinations,combinations_with_replacement
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
from fractions import Fraction as F

def value(ks,B):
    """Return an optimal LP value and transitions. Conditional rows sample a feasible path."""
    if not all(int(k)==k and k>=2 for k in ks) or B<0 or B>sum(ks) or int(B)!=B:
        raise ValueError("sizes >=2 and integer capacity in [0,total] required")
    G=len(ks)
    edges=[];ia=[];ja=[];data=[];i2=[];j2=[];v2=[]
    def node(g,z):return g*(B+1)+z
    for g,k in enumerate(ks):
        for z in range(B+1):
            for c in range(min(k-1,max(0,B-z-1))+1):
                y=z+c+int(c>0)
                h=len(edges)
                edges.append((g,z,c))
                ia.append(node(g,z));ja.append(h);data.append(1.)
                if g<G-1:
                    ia.append(node(g+1,y));ja.append(h);data.append(-1.)
                if c:
                    i2.append(g);j2.append(h);v2.append(-c/(k-1))
    i2.extend(range(G));j2.extend([len(edges)]*G);v2.extend([1.]*G)
    n=len(edges)+1
    m=G*(B+1)
    C=coo_matrix((data,(ia,ja)),shape=(m,n)).tocsr()
    D=coo_matrix((v2,(i2,j2)),shape=(G,n)).tocsr()
    ans=linprog(np.r_[np.zeros(n-1),-1],A_eq=C,b_eq=np.r_[1.,np.zeros(m-1)],
                A_ub=D,b_ub=np.zeros(G),method='highs')
    if not ans.success:raise ValueError(ans.message)
    paths={}
    for (g,z,c),flow in zip(edges,ans.x):
        if flow>1e-12:paths.setdefault((g,z),{})[c]=float(flow)
    for d in paths.values():
        s=sum(d.values())
        for c in d:d[c]/=s
    return float(ans.x[-1]),paths

def subset_value(ks,B):
    starts=np.cumsum([0]+list(ks[:-1]))
    pairs=[(i,i+j) for i,k in zip(starts,ks) for j in range(1,k)]
    columns=[[int(i in s and j in s) for i,j in pairs] for s in combinations(range(sum(ks)),B)]
    budget=np.zeros(len(columns)+1)
    budget[-1]=-1
    ans=linprog(budget,A_ub=np.c_[-np.array(columns).T,np.ones(len(pairs))],b_ub=np.zeros(len(pairs)),
                A_eq=[np.r_[np.ones(len(columns)),0]],b_eq=[1.],method='highs')
    assert ans.success
    return -float(ans.fun)

def tests():
    n=0
    for g in range(1,5):
        for ks in combinations_with_replacement(range(2,8),g):
            if sum(ks)>10:continue
            for b in range(sum(ks)+1):
                x,trans=value(ks,b)
                y=subset_value(ks,b)
                assert abs(x-y)<1e-8 and x<=b/sum(ks)+1e-8
                if len(set(ks))==1:
                    k=ks[0];q,s=divmod(b,k)
                    assert abs(x-(q*(k-1)+max(0,s-1))/(g*(k-1)))<1e-8
                n+=1
    print(n,'budgeted games matched direct subset LPs')
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--sizes',nargs='+',type=int)
    a.add_argument('--budget',type=int)
    o=a.parse_args()
    if o.sizes:
        v,paths=value(o.sizes,o.budget)
        print(v,'approx.',F(v).limit_denominator(10**5),paths)
    else:
        tests()
