"""B74. Conditional information of paid, centered, multi-option panels.

Each acquired molecule is charged once. No observed response, target prior
or model trained on a different library enters these functions.
"""
from itertools import combinations
from pathlib import Path

import numpy as np

import coverage_challenge as split
import support_design as base

REPORTS = ("geometry_checks.json",)
RIDGE = .25
N = 16
WIDTH = 6
SEALED = ("learned_swap","d_opt_binary","d_opt_exchange","query_trace_binary")


def contrast(rows,owners):
    """Return sqrt(2) times incremental Helmert rows on the paid positions."""
    rows = np.asarray(rows,dtype=int)
    h = np.zeros((len(rows),len(rows)),dtype=float)
    seen = {}
    j = 0
    for pos,i in enumerate(owners[rows]):
        last = seen.setdefault(int(i),[])
        m = len(last)
        if m:
            scale = np.sqrt(2./(m*(m+1.)))
            h[j,last] = scale
            h[j,pos] = -m*scale
            j += 1
        last.append(pos)
    return h[:j]


def eligible(menus,test,pool,ids):
    """Same whole-menu exclusions as B28, now also for previously unused menus."""
    graphs,tokens,_,_,_ = ids
    sizes,bb,pro = (menus[k].to_numpy() for k in ("size","backbone_id","protocol_id"))
    q = np.flatnonzero(test)
    forbidden = (set(bb[q]),set(pro[q]),set().union(*(graphs[i] for i in q)),
                 set().union(*(tokens[i] for i in q)))
    by_key = {}
    for k in range(len(menus)):
        for g in graphs[k]:
            by_key.setdefault(g,set()).add(bb[k])
    clean = []
    for i in range(len(menus)):
        if (test[i] or bb[i] in forbidden[0] or pro[i] in forbidden[1] or
                not graphs[i].isdisjoint(forbidden[2]) or not tokens[i].isdisjoint(forbidden[3])):
            continue
        if len(graphs[i])==len(tokens[i])==sizes[i]+1 and all(len(by_key[g])==1 for g in graphs[i]):
            clean.append(i)
    clean = np.asarray(clean,dtype=int)
    if not np.array_equal(clean[sizes[clean]==2],np.asarray(pool)):
        raise ValueError("Generalized pool does not reproduce the frozen binary pool")
    return clean


def check(menus,test,pool,ids,orders):
    clean = set(eligible(menus,test,pool,ids))
    sizes = menus["size"].to_numpy()
    owners = np.repeat(np.arange(len(sizes)),sizes)
    bb = menus.backbone_id.to_numpy()
    for name,items in orders.items():
        rows = np.asarray(items)
        if (rows.shape!=(N,) or rows.dtype.kind not in "iu" or rows.min()<0 or
                rows.max()>=len(owners) or len(set(rows))!=N):
            raise ValueError("Invalid paid positions for "+name)
        if any(len(set(keys[rows]))!=N for keys in ids[3:]):
            raise ValueError("A paid identity or graph was counted twice")
        panels = owners[rows]
        active = set(panels)
        if not active.issubset(clean) or len(set(bb[list(active)]))!=len(active):
            raise ValueError("Source eligibility or backbone violation")
        if (name in SEALED or name=="projected_binary") and any(sizes[k]!=2 for k in active):
            raise ValueError("Unexpected nonbinary support")
        for end in range(2,N+1,2):
            _,counts = np.unique(panels[:end],return_counts=True)
            if min(counts)<2 or (name.endswith("_pairs") and max(counts)>2):
                raise ValueError("Incomplete or extended pair-only menu")
            pair = panels[end-2:end]
            if pair[0]!=pair[1] and any(i not in panels[:end-2] for i in pair):
                raise ValueError("New menu not opened with two observations")


def projection(gram,owner,q,available):
    """Gram of components visible through a noisy, menu-balanced query view."""
    h = contrast(q,owner)
    counts = np.bincount(owner[q])
    # Each row belongs to exactly one parent, found at its last nonzero entry.
    where = h.shape[1]-1-np.argmax(h[:,::-1]!=0,axis=1)
    h /= np.sqrt(counts[owner[q[where]]]-1)[:,None]
    g = h @ gram[np.ix_(q,q)] @ h.T
    cross = h @ gram[np.ix_(q,available)]
    z = np.linalg.solve(np.linalg.cholesky(g+RIDGE*np.eye(len(g))),cross)
    result = np.zeros_like(gram,dtype=float)
    result[np.ix_(available,available)] = z.T @ z
    return result


def value(k,order,owner):
    h = contrast(order,owner)
    system = np.eye(len(h)) + h @ k[np.ix_(order,order)] @ h.T/RIDGE
    sign,v = np.linalg.slogdet(system)
    if sign!=1:
        raise ArithmeticError("Nonpositive information determinant")
    return float(v)


def extra_gain(k,previous,owner,rows,both):
    """Joint log determinant for two extensions using conditional innovations."""
    new = np.r_[rows,both].astype(int)
    h = contrast(new,owner)[-2:]
    if len(h)!=2 or not h[:,-2:].any(axis=0).all():
        raise ValueError("Expected two independent within-menu innovations")
    block = h @ k[np.ix_(new,new)] @ h.T
    if len(previous):
        cross = previous[:,new] @ h.T
        block -= cross.T @ cross
    sign,v = np.linalg.slogdet(np.eye(2)+block/RIDGE)
    if sign!=1:
        raise ArithmeticError("Nonpositive extension determinant")
    return float(v)


def candidates(k,owner,bb,options,rows,extend):
    a,b,parents,capacity,diag,by_parent = options
    active = set(owner[np.asarray(rows,dtype=int)])
    if rows:
        chosen = np.asarray(rows,dtype=int)
        h = contrast(chosen,owner)
        cross = h @ k[chosen,:]
        previous = np.linalg.solve(np.linalg.cholesky(cross[:,chosen]@h.T+RIDGE*np.eye(len(h))),cross)
        diffs = previous[:,a]-previous[:,b]
        var = diag-np.einsum("ij,ij->j",diffs,diffs)
        free = ~np.isin(bb[parents],bb[list(active)])
    else:
        previous = np.empty((0,len(k)))
        var = diag
        free = np.ones(len(a),dtype=bool)
    if np.min(var)<-1e-7:
        raise ValueError("Negative conditional variance")
    gain = np.log1p(np.maximum(0.,var)/RIDGE)
    # Keep the best six successors per state plus six for each reserve
    # stratum. Exact ties are resolved by position order, never by a score.
    left = sorted(i for p in active for i in by_parent[p] if i not in rows)
    reserve = np.minimum(2,capacity+len(left))
    rank = np.argsort(-gain,kind="stable")
    for t in range(3):
        for i in rank[(free & (reserve==t))[rank]][:WIDTH]:
            yield rows+(int(a[i]),int(b[i])),float(gain[i]),t
    if extend:
        for both in combinations(left,2):
            yield rows+both,extra_gain(k,previous,owner,rows,both),min(2,len(left)-2)


def plan(k,owner,bb,by_parent,extend):
    """Maximize the sum of prefix information with a bounded deterministic beam."""
    pairs = [(a,b,p,len(seq)-2) for p,seq in by_parent.items() for a,b in combinations(seq,2)]
    if not pairs:
        raise ValueError("No feasible references")
    a,b,parents,capacity = np.array(pairs,dtype=int).T
    options = a,b,parents,capacity,k[a,a]+k[b,b]-2*k[a,b],by_parent
    beam = [(0.,0.,(),0)]
    for end in range(2,N+1,2):
        proposals = {}
        for total,current,rows,_ in beam:
            for new,delta,room in candidates(k,owner,bb,options,rows,extend):
                key = tuple(sorted(new))
                v = current+delta
                item = (total+v,v,new,room)
                old = proposals.get(key)
                if old is None or item[0]>old[0]+1.e-12 or (abs(item[0]-old[0])<=1.e-12 and new<old[2]):
                    proposals[key] = item
        ordered = sorted(proposals.values(),key=lambda r:(-r[0],r[2]))
        if not ordered:
            raise ValueError("Beam has no complete purchase")
        beam = ordered[:WIDTH]
        # Reserve two additional paths so two triplets can be bought in
        # three two-molecule batches even when binary menus dominate early.
        # Keep the same capacity strata in the two pair-only ablations.
        if end<N:
            for t in (1,2):
                branch = next((r for r in ordered if r[3]==t),None)
                if branch is not None and branch not in beam:
                    beam.append(branch)
    total,_,winner,_ = beam[0]
    direct = [value(k,winner[:end],owner) for end in range(2,N+1,2)]
    if not np.isclose(total,sum(direct),rtol=1.e-8,atol=1.e-8):
        raise ArithmeticError("Schur updates and direct information disagree")
    return np.array(winner,dtype=int),float(np.mean(direct))


def main(out:Path,threads:int):
    if threads<1 or base.RIDGE!=RIDGE:
        raise ValueError("Unexpected ridge or thread count")
    rng = np.random.default_rng(74013)
    owner = np.repeat(np.arange(12),[3,3,4,2,2,2,2,2,2,2,3,2])
    basis = rng.normal(size=(len(owner),12))
    k = basis @ basis.T/12.
    q = np.flatnonzero(owner>=10)
    support = np.flatnonzero(owner<10)
    projected = projection(k,owner,q,support)
    if (np.linalg.eigvalsh(projected).min() < -1e-7 or
        np.linalg.eigvalsh((k-projected)[np.ix_(support,support)]).min() < -1e-7):
        raise ArithmeticError("Invalid projection")
    cases = ((0,1,3,4),(6,7,10,11))
    for prev,extra in zip(cases,((2,5),(8,9)),strict=True):
        h = contrast(prev,owner)
        c = h@k[list(prev),:]
        cond = np.linalg.solve(np.linalg.cholesky(c[:,list(prev)]@h.T+RIDGE*np.eye(len(h))),c)
        gain = extra_gain(k,cond,owner,prev,extra)
        full = prev+extra
        mat = contrast(full,owner)
        if not (np.isclose(gain,value(k,full,owner)-value(k,prev,owner)) and
                np.isclose(value(k,full,owner),value(k,full[::-1],owner)) and
                np.allclose(mat@mat.T,2*np.eye(len(mat))) and np.allclose(mat@np.ones(len(full)),0)):
            raise ArithmeticError("Joint extension or basis check failed")
    seqs = {i:np.flatnonzero(owner==i).tolist() for i in range(10)}
    for gram in (k,projected):
        plan(gram,owner,np.arange(12),seqs,True)
    result = dict(status="OK",extension_checks=2,beam_checks=2)
    split.write(out/REPORTS[0],dict(**result,width=WIDTH,seed=74013,ridge=RIDGE,
        meaning="Synthetic algebra checks only. No empirical superiority implied."))
    print("B_GEOMETRY_OK extensions=2/2 beam=2/2",flush=True)
    return result
