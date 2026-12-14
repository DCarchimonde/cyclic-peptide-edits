"""Small exact tests of the universal extremizer, nested lists, and pooled knapsack."""
import json,itertools
from pathlib import Path
from scipy.optimize import linprog
from forest import *
def check():
    r=np.random.default_rng(1247);stats=dict(instances=0,subsets=0,lp=0,pooled=0);maxerr=0
    for n in range(2,10):
        edges=[(i,j) for i in range(n) for j in range(n) if i!=j]
        if n<=6:
            cuts=np.arange(1,(1<<n)-1)
            A=np.array([((cuts>>j)&1)*(1-((cuts>>i)&1)) for i,j in edges])
        for row in range(60):
            b=r.integers(0,[2,4,97,1000000][row%4],size=(n,n))
            np.fill_diagonal(b,0)
            cert=dual(b);stats['instances']+=1;stats['subsets']+=certify(b,cert)
            if n<=6 and row<8:
                for h in range(1,1<<n):
                    result=linprog(-1.*((cuts&h)==0),A_ub=A,b_ub=[b[i,j] for i,j in edges])
                    error=abs(sum(w for m,w in cert if not m&h)+result.fun)
                    assert result.success and error<1e-5
                    stats['lp']+=1;maxerr=max(maxerr,error)
    for i in range(24):
        cases=[]
        for n in r.integers(3,6,size=4):
            b=r.integers(0,147,size=(n,n))
            cases.append(schedules(dual(b),n))
        perf={}
        for k in itertools.product(*cases):
            t=sum(k);perf[t]=max(perf.get(t,0),sum(o[j][0] for o,j in zip(cases,k)))
        for cap in range(sum(max(c) for c in cases)+1):
            plan=pack(cases,cap)
            if cap in perf:assert sum(c[len(q)][0] for c,q in zip(cases,plan))==perf[cap]
            else:assert plan is None
            stats['pooled']+=1
    stats['lp_max_error']=float(maxerr);print(json.dumps(stats,indent=2))
if __name__=='__main__':check()
