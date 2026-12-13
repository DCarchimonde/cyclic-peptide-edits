"""B93. Exact two-pass search for a nested schedule on a common finite set."""
from itertools import permutations

import numpy as np

import coverage_challenge as split
import transport_search as old

REPORTS = ("path_checks.json",)
K, WIDTH, RIDGE = old.K, old.WIDTH, old.RIDGE
NAMES = ("balanced_path","free_path","locked_transfer","locked_volume","rank_sum","geometry_path")


def fraction(v):
    """Weak empirical CDF. A tied maximum gets one, including a constant criterion."""
    v = np.round(v,12)
    if not len(v) or not np.isfinite(v).all():
        raise ValueError("Empty or nonfinite rank inputs")
    return np.searchsorted(np.sort(v),v,side="right")/len(v)


def lattice(r,c,b,w,bb,short,k):
    m = len(short)
    if not (1<=k<=m<=16) or len(set(short))!=m or len(set(bb[short]))<k:
        raise ValueError("Invalid finite pool")
    _,codes = np.unique(bb[short],return_inverse=True)
    ans = []
    for take,mask,prev in old.levels(m,k):
        ok = np.all(np.diff(np.sort(codes[take],axis=1),axis=1)!=0,axis=1)
        ids = short[take[ok]]
        # Real, volume and geometry are evaluated on exactly the same feasible sets.
        raw = np.stack([old.values(r,c,b,w,ids),
                        old.values(r,c,b,w,ids,np.zeros(len(bb))),
                        old.values(r,c,c/np.sqrt(2*np.pi),w,ids)],axis=1)
        ans.append((take[ok],mask[ok],prev[ok],raw))
    return ans


def prepare(layers,first):
    """Rank within the attainable universe at each budget, given any fixed pilot."""
    ans = []
    for take,mask,prev,raw in layers:
        if first is not None:
            ok = (mask & (1<<int(first)))!=0
            take,mask,prev,raw = take[ok],mask[ok],prev[ok],raw[ok]
        ranks = np.stack([fraction(column) for column in raw.T],axis=1)
        ans.append((take,mask,prev,raw,ranks))
    return ans


def solve(layers,m,mode):
    """Maximize the minimum rank over all prefixes and both criteria, then their sum.

    The second pass is necessary. Prefixes below the best bottleneck at a node
    can still have a better total once a later prefix constrains the bottleneck.
    """
    if mode not in ("joint","geometry","mean","utility","volume"):
        raise ValueError(mode)
    size = 1<<m
    joint = mode in ("joint","geometry")
    u = 2 if mode=="geometry" else 0
    floor = 0.
    if joint:
        bound = np.full(size,-np.inf)
        bound[0] = 1.
        for _,mask,prev,_,q in layers:
            local = np.minimum(q[:,u],q[:,1])
            bound[mask] = np.minimum(local,np.max(bound[prev],axis=1))
        floor = float(bound[mask].max())
        if not 0<floor<=1:
            raise ArithmeticError("No feasible bottleneck")
    best = np.full(size,-np.inf)
    best[0] = 0.
    parent = np.full(size,-1,dtype=int)
    local_min = np.zeros(size)
    score = np.zeros(size)
    for _,mask,prev,raw,q in layers:
        local_min[mask] = np.minimum(q[:,u],q[:,1])
        score[mask] = (raw[:,0] if mode=="utility" else raw[:,1] if mode=="volume"
                       else .5*(q[:,u]+q[:,1]))
        pred = prev[np.arange(len(mask)),np.argmax(best[prev],axis=1)]
        parent[mask] = pred
        best[mask] = np.where(local_min[mask]>=floor,best[pred]+score[mask],-np.inf)
    node = int(mask[np.argmax(best[mask])])
    optimum = float(best[node])
    if not np.isfinite(optimum):
        raise ArithmeticError("No complete path")
    order,seen = [],[]
    while node:
        seen.append(node)
        prev = int(parent[node])
        if prev<0 or prev>=node or (prev & node)!=prev or (node ^ prev).bit_count()!=1:
            raise ArithmeticError("Broken predecessor")
        order.append((node ^ prev).bit_length()-1)
        node = prev
    minimum = float(local_min[seen].min())
    error = float(abs(score[seen].sum()-optimum))
    if len(order)!=len(layers) or (joint and minimum!=floor) or error>1.e-8:
        raise ArithmeticError("Inconsistent optimization certificate")
    return np.asarray(order[::-1],int),minimum,optimum/len(layers),error


def design(r,c,b,w,bb,anchors,replay):
    """The two B88 schedules are checked for optimal objective values, never used for fitting."""
    initial = old.greedy(r,c,b,w,bb)
    locked = list(dict.fromkeys(anchors.ravel().tolist()))
    ranked = np.argsort(-old.additions(r,c,b,w,[],np.arange(len(bb))),kind="stable")
    options = list(dict.fromkeys(locked+initial.tolist()+ranked.tolist()))
    short = np.asarray(options[:max(WIDTH,len(locked))],int)
    if short[0]!=anchors[0,0] or not set(anchors.ravel()).issubset(set(short)):
        raise ValueError("Original controls not available")
    layers = lattice(r,c,b,w,bb,short,K)
    free, fixed = prepare(layers,None),prepare(layers,0)
    errors = []
    for mode,bonus,order in zip(("utility","volume"),(None,np.zeros(len(bb))),replay,strict=True):
        if not set(order).issubset(set(short)) or len(set(bb[order]))!=K:
            raise ValueError("Different archived search pool")
        _,_,value,delta = solve(free,len(short),mode)
        actual = np.mean([old.direct(r,c,b,w,order[:i],bonus) for i in range(1,K+1)])
        errors.extend((delta,float(abs(actual-value))))
    paths = {}
    stats = dict(shortlist=len(short),states=sum(len(x[1]) for x in layers),
                 locked_states=sum(len(x[1]) for x in fixed))
    for name,mode,table in zip(NAMES,("joint","joint","utility","volume","mean","geometry"),
                               (fixed,free,fixed,fixed,fixed,fixed),strict=True):
        order,low,value,delta = solve(table,len(short),mode)
        errors.append(delta)
        paths[name] = seq = short[order]
        if (table is fixed and seq[0]!=short[0]) or len(set(bb[seq]))!=K:
            raise ValueError("Pilot or distinct-backbone constraint failed")
        stats[name+"_min_rank"] = low
        stats[name+"_value"] = value
        # Independent direct evaluations of the prefix scores on the winning path.
        for i in range(1,K+1):
            _,masks,_,raw,_ = table[i-1]
            node = int(np.sum(1<<order[:i]))
            row = raw[np.flatnonzero(masks==node).item()]
            for column,vec,bonus in ((0,b,None),(1,b,np.zeros(len(bb))),(2,c/np.sqrt(2*np.pi),None)):
                errors.append(float(abs(row[column]-old.direct(r,c,vec,w,seq[:i],bonus))))
    if not np.isfinite(errors).all() or max(errors)>1.e-8:
        raise ArithmeticError("B88 objective or prefix replay failed")
    primary = paths["balanced_path"]
    stats.update(max_check=max(errors),differs_det=not np.array_equal(primary,anchors[0]),
                 differs_exchange=not np.array_equal(primary,anchors[1]),
                 differs_mean=not np.array_equal(primary,paths["rank_sum"]),
                 free_changes_pilot=bool(paths["free_path"][0]!=anchors[0,0]))
    return paths,stats


def main(out,threads):
    """Compare with exhaustive permutations including infeasible duplicate backbones."""
    rng = np.random.default_rng(93017)
    x = rng.normal(size=(7,6))
    r = x@x.T+np.eye(7)*RIDGE
    c = rng.normal(size=(9,6))@x.T
    b = rng.normal(size=c.shape)
    bb = np.asarray([0,0,1,2,3,4,4])
    levels = lattice(r,c,b,np.full(len(c),1./len(c)),bb,np.arange(7),4)
    tests = {}
    for locked in (None,0,3):
        table = prepare(levels,locked)
        eligible = [o for o in permutations(range(7),4)
                    if (locked is None or o[0]==locked) and len(set(bb[list(o)]))==4]
        qrows = {int(node):(v,q) for _,masks,_,raw,ranks in table
                 for node,v,q in zip(masks,raw,ranks,strict=True)}
        for mode in ("joint","geometry","mean","utility","volume"):
            def evaluate(order):
                seq = [qrows[sum(1<<int(j) for j in order[:i])] for i in range(1,5)]
                values,ranks = map(np.asarray,zip(*seq))
                both = ranks[:,[2 if mode=="geometry" else 0,1]]
                return (float(both.min()) if mode in ("joint","geometry") else 0.,
                        float(values[:,0].mean() if mode=="utility" else
                              values[:,1].mean() if mode=="volume" else both.mean()))
            order,floor,total,_ = solve(table,7,mode)
            goal = max(evaluate(o) for o in eligible)
            tests[f"{mode}_{locked}"] = bool(tuple(order) in eligible and
                np.allclose(evaluate(order),goal,atol=1.e-10,rtol=0) and
                abs(goal[1]-total)<1.e-10 and (not goal[0] or goal[0]==floor))
    tests["ties"] = np.array_equal(fraction(np.array([4.,4.,1.,2.])),[1.,1.,.25,.50])
    tests["constant"] = bool(np.all(fraction(np.ones(10))==1.))
    tests["monotonic"] = np.array_equal(fraction(b[0]),fraction(np.exp(b[0])))
    result = dict(status="OK" if all(tests.values()) else "REVIEW",checks=len(tests),passed=sum(tests.values()))
    split.write(out/REPORTS[0],dict(**result,tests=tests,seed=93017))
    print("B_PATH_SEARCH_{status} checks={passed}/{checks}".format(**result),flush=True)
    return result
