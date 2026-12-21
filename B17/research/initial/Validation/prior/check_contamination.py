"""Verify the common-penalty contamination formula using exact integer arithmetic."""
from itertools import combinations_with_replacement, product
import json
if not __debug__: raise RuntimeError("Please enable assertions.")

# A skip costs 0 and its effective set contains the leader. Other plans
# pay for their entire set. Every component spends exactly four readings.
plans=[((0,i),(0,j)) for i in [1,2] for j in [1,2,3]]+[((0,),(0,1,2,3))]
base=plans[0]
profiles=list(product(product(range(2),repeat=3),product(range(3),repeat=4)))
forecast=[((1,0,0),(0,0,2,0)),((0,1,1),(0,0,1,2)),
          ((0,0,1),(0,1,2,1)),((0,0,1),(0,0,2,2))]
def regret(x,p):
    return tuple(max(row)-max(row[i] for i in inds) for row,inds in zip(x,p))
def benefit(r,baseline,f):
    return sum(f[k] for k in baseline)-sum(f[k] for k in r)
fs=[[0,h+s0,h+s0+s1] for h,s0,s1 in product((0,1),(1,3),(1,3))]
L=len(forecast)
eps_den=4
total=0
strict=0
for mix in combinations_with_replacement(plans,2):
    q=[sum(1 not in plan[g] for plan in mix) for g in (0,1)]
    def pair(x):
        return [regret(x,t) for t in mix],regret(x,base)
    prior=[pair(x) for x in forecast]
    complete=[pair(x) for x in profiles]
    # Hit advantage at 0, then the signed areas on [0,1) and [1,2).
    C=[sum((u<=k)-(v<=k) for z,b in prior for a in z for u,v in zip(a,b)) for k in (0,1)]
    def gain(table,f):
        z,b=table
        return sum(benefit(a,b,f) for a in z)
    prior_score=[sum(gain(table,f) for table in prior) for f in fs]
    bad_score=[min(gain(table,f) for table in complete) for f in fs]
    assert bad_score==[-q[0]*f[1]-q[1]*f[2] for f in fs]
    for e in range(eps_den+1):
        direct=min((eps_den-e)*p+e*L*b for p,b in zip(prior_score,bad_score))
        C0=(eps_den-e)*C[0]-e*L*sum(q)
        C1=(eps_den-e)*C[1]-e*L*q[1]
        analytic=min(C0,0)+min(C0,3*C0)+min(C1,3*C1)
        assert analytic==direct
        separate=(eps_den-e)*min(prior_score)+e*L*min(bad_score)
        assert separate<=direct
        strict+=int(separate<direct)
        total+=1
print(json.dumps(dict(static_plans=len(plans),adverse_tables=len(profiles),
                      penalty_vertices=len(fs),mixture_fraction_checks=total,
                      separate_minima_strictly_looser=strict),indent=2))
