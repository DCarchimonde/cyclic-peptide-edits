"""B53. Remove a whole sublibrary from both sides, then select all pairs again.

Preserve the fold partition and full-panel overlap exclusions. A full replay
precedes the omissions. Common random permutations are filtered per omission.
"""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
import cluster_review as audit
import coverage_challenge as split
import heldout_design as study
import paired_budget as b46
import query_design as query
import source_swap
import support_design as base

PIN = "e8aa963dc173bc7f72192087d9e6f6bc934350417e57dd585f4cbea2a95fced3"
REG = ("trace","dopt","random")
METRICS = ("regret","hit","large_loss")
N, R = 8, 32


def reference():
    p = base.ROOT/"diagnostic_review/budget_effects.csv"
    lf = p.read_bytes().replace(b"\r\n",b"\n")
    if PIN not in {hashlib.sha256(x).hexdigest() for x in (lf,lf.replace(b"\n",b"\r\n"))}:
        raise ValueError("Restore B46 budget results")
    tab = pd.read_csv(p,float_precision="round_trip")
    use = tab.loc[tab.budget.eq(16)&tab.control_budget.eq(16)&
                  tab.control.isin(["d_opt_binary","random_binary"])]
    if len(use)!=4 or study.NBUY!=N or b46.STREAMS!=R or study.REPS!=tuple(range(1,21)):
        raise ValueError("Unexpected primary arms or layout count")
    return use.set_index(["target","control"],verify_integrity=True)


def random_prefix(perm,bb,allowed):
    out = {}
    for k in perm[allowed[perm]]:
        out.setdefault(bb[k],int(k))
        if len(out)==N:
            return list(out.values())
    raise ValueError("Not enough distinct donor backbones")


def schedule(menus,gram,qmask,pool,perms,bb):
    # Same tie breaking and fallback as the B28 acquisition code.
    ids = menus.left.to_numpy()[pool]
    backbone = bb[pool]
    if len(set(backbone))<N:
        return None
    kernel = query.contrast_kernel(gram,ids,ids+1,ids,ids+1)
    rem = kernel.copy()
    ok = np.ones(len(ids),dtype=bool)
    dopt = []
    for _ in range(N):
        k = study._choose(np.diag(rem),backbone,ok)
        dopt.append(k)
        study._subtract(rem,k)
    i,j,w = query.query_contrasts(menus,qmask)
    cross = query.contrast_kernel(gram,i,j,ids,ids+1)
    rem = kernel.copy()
    ok[:] = True
    trace = []
    for _ in range(N):
        k = study._choose((w @ (cross**2))/(base.RIDGE+np.diag(rem)),backbone,ok,dopt)
        trace.append(k)
        cross -= np.outer(cross[:,k].copy(),rem[:,k])/(base.RIDGE+rem[k,k])
        study._subtract(rem,k)
    allowed = np.zeros(len(menus),bool)
    allowed[pool] = True
    orders = np.asarray([pool[trace],pool[dopt],*[random_prefix(perm,bb,allowed) for perm in perms]])
    if (orders.shape!=(R+2,N) or qmask[orders].any() or not allowed[orders].all()
            or any(len(set(b))!=N for b in bb[orders])):
        raise ValueError("Invalid panel order")
    return orders


def score(menus,gram,qmask,orders,truth):
    view = menus.loc[qmask].reset_index(drop=True).copy()
    view["left"] = view["size"].cumsum()-view["size"]
    q = np.flatnonzero(np.repeat(qmask,menus["size"].to_numpy()))
    left = menus.left.to_numpy()[orders]
    right = left+1
    system = (gram[left[:,:,None],left[:,None,:]]-gram[left[:,:,None],right[:,None,:]]
             -gram[right[:,:,None],left[:,None,:]]+gram[right[:,:,None],right[:,None,:]])
    residuals = truth[left]-truth[right]
    coeff = np.linalg.solve(system+base.RIDGE*np.eye(N),residuals[...,None])[...,0]
    cross = gram[q[:,None,None],left]-gram[q[:,None,None],right]
    pred = np.einsum("qsi,si->qs",cross,coeff)
    if not np.isfinite(pred).all():
        raise ValueError("Nonfinite panel forecast")
    regret,hit = base.outcomes(truth[q],pred,view)
    raw = np.stack([regret,hit,regret>=audit.LARGE],axis=2)
    return np.concatenate((raw[:,:2],raw[:,2:].mean(axis=1,keepdims=True)),axis=1)


def collect(idx,source,frame,ref,rows,replay,summary):
    menus = base.groups(frame,base.SOURCES[source])
    identity = study.identities(frame,menus)
    layouts = study.layouts(idx,source,menus,identity,[])
    gram = base.design_matrix(frame[source_swap.STRUCTURE])
    truth = frame.variant_y.to_numpy(float)
    proto,bb = menus.protocol_id.to_numpy(),menus.backbone_id.to_numpy()
    if menus.protocol_id.isna().any() or len(layouts)!=100:
        raise ValueError("Bad panel metadata")
    cache = []
    counts = np.zeros(len(menus),int)
    totals = np.zeros((len(menus),3,3))
    for tag,test,pool in layouts:
        perms = [np.random.default_rng([b46.SEED,0,idx,tag["rep"],tag["block"],s]).permutation(pool)
                 for s in range(R)]
        original = schedule(menus,gram,test,pool,perms,bb)
        if original is None:
            raise ValueError("Original acquisition infeasible")
        measured = score(menus,gram,test,original,truth)
        counts[test] += 1
        totals[test] += measured
        cache.append((test,pool,perms,original,measured))
    if not np.all(counts==20):
        raise ValueError("Incomplete layout replay")
    totals /= 20
    for k,label in enumerate(("trace","d_opt_binary","random_binary")):
        old = ref.loc[(source,label if k else "random_binary")]
        for metric,value in zip(METRICS,totals[:,k].mean(axis=0),strict=True):
            archived = float(old[("control_" if k else "")+metric])
            replay.append(dict(target=source,arm=label,metric=metric,archived=archived,observed=value,
                               match=bool(np.isclose(value,archived,rtol=0,atol=1.e-7))))
    if not all(r["match"] for r in replay if r["target"]==source):
        raise ValueError("B46 results did not reproduce for "+source)
    labels = sorted(set(proto))
    for it,key in enumerate(labels,1):
        keep = proto!=key
        count = np.zeros(len(menus),int)
        sum_values = np.zeros((3,3))
        changes,impossible,active = 0,0,0
        for test,pool,perms,original,measured in cache:
            q = test & keep
            if not q.any():
                continue
            active += 1
            surviving = pool[keep[pool]]
            if len(surviving)==len(pool) and np.array_equal(q,test):
                scores = measured
            else:
                orders = schedule(menus,gram,q,surviving,perms,bb)
                if orders is None:
                    impossible += 1
                    continue
                changes += int(set(orders[0])!=set(original[0]))
                scores = score(menus,gram,q,orders,truth)
            count[q] += 1
            sum_values += scores.sum(axis=0)
        tag = dict(target=source,omitted=key,parents=int(keep.sum()),active_folds=active,
                   trace_sets_changed=changes,infeasible_folds=impossible)
        if impossible:
            rows.append(tag)
            continue
        if not np.all(count[keep]==20) or count[~keep].any():
            raise ValueError("Missing query after sublibrary omission")
        replanned = sum_values/count.sum()
        fixed = totals[keep].mean(axis=0)
        for k,control in ((1,"dopt"),(2,"random")):
            report = dict(**tag,control=control)
            for j,metric in enumerate(METRICS):
                report["fixed_delta_"+metric] = fixed[0,j]-fixed[k,j]
                report["new_delta_"+metric] = replanned[0,j]-replanned[k,j]
                report["trace_"+metric] = replanned[0,j]
                report["control_"+metric] = replanned[k,j]
            rows.append(report)
        if it%5==0 or it==len(labels):
            print(f"B53 {source} {it}/{len(labels)} omissions",flush=True)
    for k,arm in ((1,"dopt"),(2,"random")):
        table = [r for r in rows if r["target"]==source and r.get("control")==arm]
        d = [r["new_delta_regret"] for r in table]
        changes = [abs(r["new_delta_regret"]-r["fixed_delta_regret"]) for r in table]
        summary.append(dict(target=source,control=arm,protocols=len(labels),complete=len(d),
            baseline_delta=totals[:,0,0].mean()-totals[:,k,0].mean(),
            minimum=min(d) if d else None,maximum=max(d) if d else None,
            largest_change_from_fixed=max(changes) if d else None,
            lower=sum(int(v < -1.e-7) for v in d)))


def main(out:Path,threads:int):
    ref = reference()
    data,_ = base.frozen_inputs()
    rows,replay,summary = [],[],[]
    with threadpool_limits(limits=threads):
        for idx,source in enumerate(base.SOURCES):
            frame = data.loc[data.source.eq(source)].reset_index(drop=True)
            collect(idx,source,frame,ref,rows,replay,summary)
    pd.DataFrame(rows).to_csv(out/"omission_details.csv",index=False)
    pd.DataFrame(summary).to_csv(out/"omission_summary.csv",index=False)
    pd.DataFrame(replay).to_csv(out/"omission_replay.csv",index=False)
    ok = len(replay)==18 and all(r["complete"]==r["protocols"] for r in summary)
    result = dict(status="OK" if ok else "REVIEW",replay=len(replay),sources=2,
        omissions=sum(s["protocols"] for s in summary if s["control"]=="random"),
        always_lower_vs_random=sum(int(s["lower"]==s["protocols"]) for s in summary if s["control"]=="random"))
    split.write(out/"omission_status.json",dict(**result,reference=PIN,streams=R,
        estimand="Trace minus comparator with 16 measurements per fold. Negative regret differences favor Trace.",
        design="Delete each protocol as both donor and query. Retain original fold labels and overlap exclusions. "
               "Filter the same random permutations, reselect all pairs, and update from zero again.",
        limit="A sensitivity range conditional on two studies. No coverage probability or independent sample claim."))
    print("B_OMISSION_{status} replay={replay}/18 omissions={omissions}".format(**result),flush=True)
    return result
