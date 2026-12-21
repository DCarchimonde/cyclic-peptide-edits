"""Finite, exhaustive synthetic illustrations for other.md. Python 3 standard library only."""
from itertools import product
import json
def static_test():
    # Four items. All equal-weight, two-atom lotteries over all 15 nonempty sets.
    n=4
    panels=[tuple(i for i in range(n) if h>>i & 1) for h in range(1,2**n)]
    lotteries=[(i,j) for i in range(len(panels)) for j in range(i,len(panels))]
    hits=[[int(bool(set(s)&set(t))) for t in panels] for s in panels]
    rows=list(product(range(3),repeat=n))
    num=0
    for f in [(0,1,2),(0,2,3),(0,1,4),(0,0,1)]:
        # Doubled expectations to use integer arithmetic.
        reg=[[f[max(row)-max(row[i] for i in s)] for row in rows] for s in panels]
        loss=[[a+b for a,b in zip(reg[i],reg[j])] for i,j in lotteries]
        reach=[[a+b for a,b in zip(hits[i],hits[j])] for i,j in lotteries]
        for u,(i,j) in enumerate(lotteries):
            for v,(l,r) in enumerate(lotteries):
                observed=min(b-a for a,b in zip(loss[u],loss[v]))
                expected=f[2]*min(a-b for a,b in zip(reach[u],reach[v]))
                assert observed==expected
                if l==r:
                    assert observed==-f[2]*(2-min(sum(x in panels[y] for y in (i,j)) for x in panels[l]))
                num+=1
    return num

def adaptive_test():
    # Four products, three levels. One initial observation, then ask one of
    # the other three or stop depending on its value.
    n=4
    rows=list(product(range(3),repeat=n))
    choices=[(i,s) for i in range(n) for s in product(range(n),repeat=3)]
    # If s[x_i]==i then the policy stops at its first observation.
    def logs(rule):
        i,s=rule
        z=[]
        for x in rows:
            j=s[x[i]]
            z.append((1<<i|1<<j,max(x[i],x[j])))
        return z
    H=list(map(logs,choices))
    count=0
    for a in H:
        for b in H:
            direct=max(u[1]-v[1] for u,v in zip(a,b))
            exit_floor=min((v[1] for u,v in zip(a,b) if u[0]&~v[0]),default=2)
            assert direct==2-exit_floor
            count+=1
    # Two-atom finite mixtures for a fixed subfamily with representative policies.
    # Only score-table values available in b's mixtures may enter the transcript.
    sub=[H[i] for i in [0,1,6,13,22,46,66,71,77,112,130,178,211,250]]
    mixes=[(a,b) for i,a in enumerate(sub) for b in sub[i:]]
    num=0
    for left,right in mixes:
        union=[u[0]|v[0] for u,v in zip(left,right)]
        b=[u[1]+v[1] for u,v in zip(left,right)]
        for a1,a2 in mixes:
            direct=max(u[1]+v[1]-w for u,v,w in zip(a1,a2,b))
            upper=max((2 if u[0]&~s else u[1])+(2 if v[0]&~s else v[1])-w
                      for u,v,w,s in zip(a1,a2,b,union))
            assert direct==upper
            num+=1
    return count,num

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Please enable assertions.")
    static=static_test()
    d,m=adaptive_test()
    print(json.dumps(dict(static_penalty_comparisons=static,deterministic_adaptive_pairs=d,
                          mixed_adaptive_pairs=m,synthetic_profiles_per_check=81),indent=2))
