"""B68. Create a common, response-free set of interventions on two D-opt orders."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import coverage_challenge as split
import exchange_orders as prev
import heldout_design as study
import query_design as query
import source_swap
import support_design as base

REPORTS = ("proposal_checks.csv", "proposal_status.json")
PIN = "fc711ce29af5e5f197b6b4c4fab7e66c9a3be7c1acfbdc561d5ed6653eda59e8"
SEED = 680013
ANCHORS = ("d_opt_binary", "d_opt_exchange")
CONTROLS = (*ANCHORS, "protocol_exchange", "query_trace_binary")
FEATURES = ("options","prior_sd","anchor_sd","candidate_sd","plus","minus","early","late",
            "anchor_fraction","candidate_fraction","switch","gain_switch","loss_switch",
            "cold_start","lost_coverage","largest_step","last_sd","early_switch","late_switch",
            "max_switch","alignment","early_plus","early_minus","first_changed_fraction")
K = 8


def restore(out, threads):
    def intact(p):
        lf = p.read_bytes().replace(b"\r\n", b"\n")
        return PIN in {hashlib.sha256(v).hexdigest() for v in (lf,lf.replace(b"\n", b"\r\n"))}
    for f in sorted((base.ROOT.parent/"runs").glob("exchange-experiment_*/"+prev.FROZEN),reverse=True):
        if f.is_file() and intact(f):
            return json.loads(f.read_bytes()), True
    print("B68 Rebuilding missing B63 structural plans only.",flush=True)
    tmp = out/"rebuilt_local"
    tmp.mkdir()
    prev.main(tmp,threads)
    if not intact(tmp/prev.FROZEN):
        raise ValueError("Restore the original B63 exchange_plans_local.json")
    return json.loads((tmp/prev.FROZEN).read_bytes()), False


def contrasts(gram, menus, test, pool):
    i,j,w = query.query_contrasts(menus,test)
    x = menus.left.to_numpy()[pool]
    cov = query.contrast_kernel(gram,x,x+1,x,x+1)
    cross = query.contrast_kernel(gram,i,j,x,x+1)
    var = gram[i,i]+gram[j,j]-2*gram[i,j]
    size = menus["size"].to_numpy()[test]
    counts = size*(size-1)//2
    if len(w)!=counts.sum() or not np.isclose(w.sum(),1.) or np.min(var)<-1e-8:
        raise ValueError("Invalid contrast set")
    return cov,cross,np.maximum(0.,var),w,size,counts


def propose(cov,cross,w,anchors,bb,rng):
    """Two candidates per position and anchor. Never reuse a backbone in a purchase."""
    proposals = {}
    for name,root in zip(ANCHORS,anchors,strict=True):
        proposals.setdefault(tuple(root),name)
    for name,root in zip(ANCHORS,anchors,strict=True):
        cond,remaining = cov.copy(),cross.copy()
        captured = np.zeros(len(w))
        for k,old in enumerate(root):
            # For a binary Gaussian contrast, expected reduction in decision
            # regret is proportional to the SD of the conditional mean.
            denom = np.diag(cond)+base.RIDGE
            merit = w @ np.sqrt(np.maximum(0.,captured[:,None]+remaining**2/denom))
            ok = ~np.isin(bb,bb[root[np.arange(K)!=k]])
            ok[old] = False
            choices = np.flatnonzero(ok)
            if len(choices):
                best = int(choices[np.argmax(merit[choices])])
                rest = choices[choices!=best]
                options = [("value",best)]
                if len(rest):
                    options.append(("random",int(rng.choice(rest))))
                for mode,j in options:
                    other = root.copy()
                    other[k] = j
                    proposals.setdefault(tuple(other),f"{name}_{k+1}_{mode}")
            update = cond[:,old].copy()
            contribution = remaining[:,old].copy()
            d = denom[old]
            captured += contribution**2/d
            remaining -= np.outer(contribution,update)/d
            cond -= np.outer(update,update)/d
    return np.asarray(list(proposals),dtype=int),list(proposals.values())


def geometry(cov,cross,order):
    # Orthogonal innovations give all prefixes using a single factorization.
    g = cov[np.ix_(order,order)] + base.RIDGE*np.eye(K)
    inv = np.linalg.solve(np.linalg.cholesky(g),np.eye(K))
    innovation = cross[:,order] @ inv.T
    sd = np.sqrt(np.cumsum(innovation**2,axis=1))
    return inv,innovation,sd


def describe(cov,cross,var,size,counts,anchor,order,reference):
    r,z,a = reference
    t,v,b = geometry(cov,cross,order)
    # Both designs observe exactly the same noisy variable on a common purchase.
    together = cov[np.ix_(anchor,order)]+base.RIDGE*(anchor[:,None]==order[None,:])
    corr = r @ together @ t.T
    # Prefix diagonal covariance. Avoid allocating an n x K x K tensor.
    carry = np.zeros(len(a))
    cross_mean = np.empty_like(a)
    for k in range(K):
        carry += z[:,k]*(v[:,:k+1]@corr[k,:k+1])
        if k:
            carry += v[:,k]*(z[:,:k]@corr[:k,k])
        cross_mean[:,k] = carry
    denom = a*b
    rho = np.divide(cross_mean,denom,out=np.zeros_like(a),where=denom>1e-16)
    if np.any(np.abs(rho)>1.00001) or np.any(b*b>var[:,None]+1e-7):
        raise ArithmeticError("Invalid posterior coupling")
    switch = np.arccos(np.clip(rho,-1.,1.))/np.pi
    switch[(a<1e-8)&(b<1e-8)] = 0.
    identical = np.logical_and.accumulate(order==anchor)
    switch[:,identical] = 0.
    delta = b-a
    plus,minus = np.maximum(delta,0.),np.maximum(-delta,0.)
    sd = np.sqrt(np.maximum(var,0.))
    scale = np.maximum(sd[:,None],1e-10)
    avg = lambda x: np.mean(x,axis=1)
    early = lambda x: np.mean(x[:,:4],axis=1)
    late = lambda x: np.mean(x[:,4:],axis=1)
    features = np.column_stack((np.repeat(size,counts),sd,avg(a),avg(b),avg(plus),avg(minus),
        early(delta),late(delta),avg(a/scale),avg(b/scale),avg(switch),avg(switch*plus),
        avg(switch*minus),avg((b>1e-8)&(a<=1e-8)),avg((a>1e-8)&(b<=1e-8)),
        np.max(np.abs(v),axis=1),b[:,-1],early(switch),late(switch),np.max(switch,axis=1),
        avg(np.abs(cross[:,order])),early(plus),early(minus),np.full(len(a),np.mean(~identical))))
    # A parent with six possible contrasts has the same weight as a binary one.
    return np.add.reduceat(features,np.cumsum(counts)-counts,axis=0)/counts[:,None]


def fold(gram,menus,test,pool,identity,tag,entry,rng):
    if (tag["rep"]!=entry["rep"] or tag["block"]!=entry["block"] or
            np.flatnonzero(test).tolist()!=entry["test"]):
        raise ValueError("Query composition changed")
    where = {i:j for j,i in enumerate(pool)}
    controls = np.array([entry["orders"][k] for k in CONTROLS],dtype=int)
    roots = np.array([[where[t] for t in x] for x in controls[:2]])
    cov,cross,var,w,size,count = contrasts(gram,menus,test,pool)
    orders,names = propose(cov,cross,w,roots,menus.backbone_id.to_numpy()[pool],rng)
    if len(orders)<2 or not all(tuple(x) in set(map(tuple,orders)) for x in roots):
        raise ValueError("Incomplete proposal set")
    reference = geometry(cov,cross,roots[0])
    data = np.stack([describe(cov,cross,var,size,count,roots[0],x,reference) for x in orders])
    if (not np.isfinite(data).all() or data.shape!=(len(names),len(size),len(FEATURES))
            or np.max(abs(data[0,:,[4,5,10]]))>1e-7):
        raise ValueError("Invalid anchor representation")
    # Reversing measured contrast signs must not change any policy feature.
    flip = np.where(np.arange(len(pool))%2,1.,-1.)
    rev = cov*flip[:,None]*flip[None,:],cross*flip
    idx = len(orders)-1
    check = describe(*rev,var,size,count,roots[0],orders[idx],geometry(*rev,roots[0]))
    if not np.allclose(check,data[idx],atol=1.e-7,rtol=1.e-7):
        raise ValueError("Orientation-dependent acquisition")
    bills = study._checked_orders(menus,test,pool,dict(zip(names,pool[orders],strict=True)),identity,tag)
    if len(bills)!=len(names)*K:
        raise ValueError("Incomplete bills")
    return dict(x=data.astype(np.float32),orders=pool[orders],controls=controls,
                names=np.asarray(names),q=np.flatnonzero(test))


def load_inputs():
    tables,_ = base.frozen_inputs()
    frames = {}
    for name,n in base.SOURCES.items():
        frame = tables.loc[tables.source.eq(name)].reset_index(drop=True)
        menus = base.groups(frame,n)
        frames[name] = frame,menus,study.identities(frame,menus)
    return frames


def local(out,name,j):
    return out/"features_local"/f"{name}_{j:03d}.npz"


def main(out:Path,threads:int):
    if (base.RIDGE!=.25 or study.NBUY!=K or len(base.SOURCES)!=2 or
            source_swap.STRUCTURE!=["pair_id","parent_smiles","variant_smiles","parent_n_idx"]):
        raise ValueError("Changed kernel or benchmark")
    archive,reused = restore(out,threads)
    frames = load_inputs()
    rows,hashes = [],{}
    (out/"features_local").mkdir()
    with threadpool_limits(limits=threads):
        for idx,(name,(frame,menus,ids)) in enumerate(frames.items()):
            if archive[name]["pair_ids"]!=frame.pair_id.tolist():
                raise ValueError("Row order differs from B63")
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            rng = np.random.default_rng(SEED+idx)
            folds = study.layouts(idx,name,menus,ids,[])
            for j,((tag,test,pool),entry) in enumerate(zip(folds,archive[name]["folds"],strict=True)):
                packed = fold(gram,menus,test,pool,ids,tag,entry,rng)
                p = local(out,name,j)
                np.savez(p,**packed)
                hashes[p.name] = split.sha(p)
                rows.append(dict(**tag,queries=len(packed["q"]),proposals=len(packed["orders"]),
                                 eligible=len(pool),orientation_ok=True))
                if j%25==24:
                    print(f"B68 {name} {j+1}/100 structural action sets",flush=True)
            del gram
    if len(rows)!=200 or len(hashes)!=200:
        raise ValueError("Missing layouts")
    pd.DataFrame(rows).to_csv(out/REPORTS[0],index=False)
    result = dict(status="OK",folds=len(rows),proposals=sum(r["proposals"] for r in rows),
                  anchor_reused=reused,orientation_checks=200)
    split.write(out/REPORTS[1],dict(**result,features=FEATURES,seed=SEED,anchor_sha256=PIN,
        hashes=hashes,controls=CONTROLS,core_inputs=base.ARCHIVE))
    print("B_PROPOSALS_OK folds={folds} proposals={proposals} reused={anchor_reused}".format(**result),flush=True)
    return result


def get(out,manifest,name,j):
    p = local(out,name,j)
    if split.sha(p)!=manifest["hashes"][p.name]:
        raise ValueError("Feature file differs from B68")
    with np.load(p,allow_pickle=False) as packed:
        return {k:packed[k] for k in packed.files}

