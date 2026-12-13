"""B62. Exchange reference pairs under a prefix information constraint.

Selection is a function of the structure kernel, structural menu membership,
protocol IDs and a greedy D-optimal schedule. No measured values are arguments.
"""
from pathlib import Path
import numpy as np

import coverage_challenge as split
import query_design as query

RIDGE = 0.25
FLOOR = 0.99
TOL = 1.e-10
PRIMARY = "protocol_exchange"
CONFIGS = {PRIMARY:(True,True), "guarded_information":(True,False),
           "omission_information":(False,True), "target_information":(False,False)}
REPORTS = ("exchange_checks.json",)


def basis(n):
    """Scaled Helmert contrasts. For a binary query this is exactly [1,-1]."""
    if n<2:
        raise ValueError("Invalid menu")
    h = np.zeros((n-1,n))
    for k in range(1,n):
        h[k-1,:k] = 1.
        h[k-1,k] = -k
        h[k-1] *= np.sqrt(2./((n-1)*k*(k+1)))
    return h


def blocks(gram,starts,queries):
    """Stack the marginal covariance and each conditional covariance of donor observations."""
    left = np.asarray(starts,dtype=int)
    if len(set(np.r_[left,left+1]))!=2*len(left):
        # A pool may contain the same chemical endpoint in different rows.
        # Positions must be distinct. The purchase mask handles related backbones.
        raise ValueError("Repeated row offset")
    if not queries:
        raise ValueError("Empty queries")
    labels,indices = [],[]
    for start,n,tag in queries:
        indices.extend(range(start,start+n))
        labels.extend([str(tag)]*(n-1))
    if len(set(indices))!=len(indices) or set(indices).intersection(np.r_[left,left+1]):
        raise ValueError("Shared query and support row")
    h = np.zeros((len(labels),len(indices)))
    a = b = 0
    for _,n,_ in queries:
        h[a:a+n-1,b:b+n] = basis(n)
        a,b = a+n-1,b+n
    latent = query.contrast_kernel(gram,left,left+1,left,left+1)
    marginal = latent+np.eye(len(left))*RIDGE
    cross = h @ (gram[np.ix_(indices,left)]-gram[np.ix_(indices,left+1)])
    target = (h @ gram[np.ix_(indices,indices)]) @ h.T + np.eye(len(h))*RIDGE
    protocols = sorted(set(labels))
    scenarios = [None]+(protocols if len(protocols)>1 else [])
    covariances = [marginal]
    for omit in scenarios:
        use = np.flatnonzero([x!=omit for x in labels])
        c = cross[use]
        m = marginal - c.T @ np.linalg.solve(target[np.ix_(use,use)],c)
        covariances.append(.5*(m+m.T))
    bank = np.stack(covariances)
    if not np.isfinite(bank).all() or np.min(np.diagonal(bank,axis1=1,axis2=2))<RIDGE-1.e-7:
        raise ArithmeticError("Invalid conditional covariance")
    return bank,latent


def loginfo(bank,order):
    """Twice the total information for row 0, twice conditional residual information otherwise."""
    ids = np.asarray(order,dtype=int)
    if not len(ids):
        return np.zeros(len(bank))
    sign,x = np.linalg.slogdet(bank[:,ids[:,None],ids])
    if np.any(sign<=0):
        raise ArithmeticError("Nonpositive covariance determinant")
    return x-len(ids)*np.log(RIDGE)


def curve(bank,order):
    return np.stack([loginfo(bank,order[:j]) for j in range(1,len(order)+1)],axis=1)


def additions(bank,fixed,candidates):
    """One batched Schur solve for all proposed replacements in a given prefix."""
    f,j = np.asarray(fixed,dtype=int),np.asarray(candidates,dtype=int)
    variance = bank[:,j,j].copy()
    if len(f):
        c = bank[:,f[:,None],j]
        variance -= np.sum(c*np.linalg.solve(bank[:,f[:,None],f],c),axis=1)
    if np.min(variance)<RIDGE-1.e-7:
        raise ArithmeticError("Conditional noise floor broken")
    return loginfo(bank,f)[:,None]+np.log(variance/RIDGE)


def diagnostic(bank,anchor,order):
    ref,vals = curve(bank,anchor),curve(bank,order)
    gain = (vals[0]-vals[1:])-(ref[0]-ref[1:])
    ratio = np.divide(vals[0],ref[0],out=np.ones(len(order)),where=ref[0]>TOL)
    return dict(prefix_floor=float(ratio.min()),mean_ratio=float(ratio.mean()),
                full_gain=float(gain[0].mean()/2),worst_gain=float(gain.mean(axis=1).min()/2),
                changed_positions=int((np.asarray(anchor)!=order).sum()),
                shared_final=len(set(anchor)&set(order)))


def exchange(bank,anchor,bb,guard=True,omissions=True):
    """A single forward pass. Every accepted exchange respects every guarded prefix.

    Start at the greedy D-optimal order. Maximize the least improvement in
    integrated target information across the full and deleted-protocol views.
    With one query protocol the only valid view is the full query.
    """
    bank = bank if omissions else bank[:2]
    order = np.asarray(anchor,dtype=int).copy()
    ref = curve(bank,anchor)
    ref_value = (ref[0]-ref[1:]).mean(axis=1)
    old_objective = 0.
    for t in range(len(order)):
        fixed = np.delete(order,t)
        cand = np.flatnonzero(~np.isin(bb,bb[fixed]))
        valid = np.ones(len(cand),bool)
        integrated = np.zeros((len(bank),len(cand)))
        if t:
            integrated += curve(bank,order[:t]).sum(axis=1)[:,None]
        for k in range(t,len(order)):
            proposed = additions(bank,fixed[:k],cand)
            if guard:
                valid &= proposed[0]>=FLOOR*ref[0,k]-TOL
            integrated += proposed
        scores = ((integrated[0]-integrated[1:])/len(order)-ref_value[:,None]).min(axis=0)
        j = int(np.flatnonzero(cand==order[t]).item())
        if not valid[j] or abs(scores[j]-old_objective)>1.e-7:
            raise ArithmeticError("Failed to replay incumbent")
        win = int(np.argmax(np.where(valid,scores,-np.inf)))
        if scores[win]>scores[j]+TOL:
            order[t] = cand[win]
            old_objective = float(scores[win])
    audit = diagnostic(bank,anchor,order)
    if (len(set(bb[order]))!=len(order) or (guard and audit["prefix_floor"]<FLOOR-1.e-7)
            or audit["worst_gain"] < -1.e-7 or abs(2*audit["worst_gain"]-old_objective)>1.e-7):
        raise ArithmeticError("Final prefix, objective or purchase discrepancy")
    return order


def main(out:Path,threads:int):
    from threadpoolctl import threadpool_limits
    rng = np.random.default_rng(2026121362)
    errors = []
    def close(a,b):
        err = float(np.max(np.abs(a-b)))
        if not np.isfinite(err) or err>1.e-8:
            raise ArithmeticError("Block exchange identity failed")
        errors.append(err)
    with threadpool_limits(limits=threads):
        for n in (2,3,4,7):
            h = basis(n)
            close(h.T@h,2*(np.eye(n)-np.ones((n,n))/n)/(n-1))
        for _ in range(4):
            x = rng.normal(size=(28,14))/np.sqrt(14)
            gram = x@x.T
            starts = np.arange(0,16,2)
            queries = [(16,2,"alpha"),(18,3,"beta"),(21,4,"alpha"),(25,3,"other")]
            bank,_ = blocks(gram,starts,queries)
            p = np.r_[np.arange(16).reshape(-1,2)[:,::-1].ravel(),
                      np.arange(16,18),np.arange(18,21)[::-1],np.arange(21,25)[::-1],np.arange(25,28)]
            rev,_ = blocks(gram[np.ix_(p,p)],starts,queries)
            close(bank,rev)
            for i,tag in enumerate(("alpha","beta","other")):
                sub,_ = blocks(gram,starts,[q for q in queries if q[2]!=tag])
                close(sub[1],bank[2+i])
            for f in ([],[1],[1,3,4]):
                j = [i for i in range(8) if i not in f]
                close(additions(bank,f,j),np.column_stack([loginfo(bank,f+[k]) for k in j]))
            bb = np.array([0,1,2,3,0,4,5,5])
            for guard,omit in CONFIGS.values():
                exchange(bank,[0,1,2,3],bb,guard,omit)
            one,_ = blocks(gram,starts,queries[:1])
            close(one[1],one[0]-np.outer((gram[16]-gram[17])[starts]-(gram[16]-gram[17])[starts+1],
                                        (gram[16]-gram[17])[starts]-(gram[16]-gram[17])[starts+1])/
                  (gram[16,16]+gram[17,17]-2*gram[16,17]+RIDGE))
    result = dict(status="OK",checks=len(errors),max_error=max(errors),variants=len(CONFIGS))
    split.write(out/REPORTS[0],dict(**result,floor=FLOOR,seed=2026121362,scope="Synthetic algebra only"))
    print("B_EXCHANGE_CHECKS_OK checks={checks} variants={variants}".format(**result),flush=True)
    return result
