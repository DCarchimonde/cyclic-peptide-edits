"""B55. Freeze a nested assay order for every comparison before scoring."""
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import choice_value as cv
import contrast_features as features
import coverage_challenge as split
import heldout_design as study
import paired_budget as prior
import source_swap
import support_challenge as controls
import support_design as base

REPORTS = ("choice_diagnostics.csv","choice_orders.json")
FROZEN = "choice_orders_local.json"
FIXED = ("robust_choice","matched_choice","d_opt_binary",
         prior.TRACE,prior.NEAREST,"d_opt_exchange","robust_exchange")
ARMS = FIXED+tuple(f"random_{k:02}" for k in range(prior.STREAMS))


def freeze(tag,test,pool,menus,grams,sim,idx):
    # No assay values, pretrained predictions or outcome summaries are arguments.
    sizes = list(menus.loc[test,["left","size"]].itertuples(index=False,name=None))
    bb = menus.backbone_id.to_numpy()[pool]
    left = menus.left.to_numpy()[pool]
    if len(set(bb))<study.NBUY:
        raise ValueError("Insufficient pool")
    views,w = cv.prepare(grams,left,sizes,base.RIDGE)
    key = [idx,tag["rep"],tag["block"]]
    rng = np.random.default_rng([split.SEED,*key,28])
    baselines = study.plans(menus,test,pool,grams["full"],np.zeros(len(grams["full"])),sim,rng)
    robust = cv.greedy(views,w,bb,study.NBUY)
    matched = cv.greedy(views,w,bb,study.NBUY,matched=True)
    # Translate global menu identifiers into design-local coordinates.
    pos = {k:j for j,k in enumerate(pool)}
    det = np.array([pos[k] for k in baselines["d_opt_binary"]],dtype=int)
    updated,rg = cv.exchange(views,w,bb,robust)
    volume,dg = cv.exchange(views,w,bb,det,volume=True)
    orders = {"robust_choice":pool[robust],"matched_choice":pool[matched],
              "d_opt_binary":pool[det],prior.TRACE:baselines[prior.TRACE],
              prior.NEAREST:baselines[prior.NEAREST],"d_opt_exchange":pool[volume],
              "robust_exchange":pool[updated]}
    all_bb = menus.backbone_id.to_numpy()
    for k in range(prior.STREAMS):
        rng = np.random.default_rng([prior.SEED,0,*key,k])
        orders[f"random_{k:02}"] = prior.random_order(pool,all_bb,rng)
    if tuple(orders)!=ARMS:
        raise ValueError("Changed policy roster")
    worst_gap = 0.
    for method,order in (("robust",robust),("matched",matched)):
        for i,p in enumerate(order):
            direct = cv.exact(views,w,order[:i+1])
            expected = direct.min() if method=="robust" else direct[0]
            actual = cv.additions(views,w,order[:i],[p],matched=method=="matched")[0]
            worst_gap = max(worst_gap,abs(float(actual-expected)))
    if worst_gap>1.e-8:
        raise ArithmeticError("Direct and rank-one values disagree")
    row = dict(**tag,parents=len(sizes),binary=sum(n==2 for _,n in sizes),
        triple=sum(n==3 for _,n in sizes),larger=sum(n>3 for _,n in sizes),
        pool=len(pool),pool_backbones=len(set(bb)),oracle_error=worst_gap,
        shared_dopt=len(set(robust)&set(det)),shared_matched=len(set(robust)&set(matched)),
        robust_exchange_gain=rg,volume_exchange_gain=dg,
        replaced_robust=int((updated!=robust).sum()),replaced_volume=int((volume!=det).sum()))
    for label,s in (("robust",robust),("dopt",det),("matched",matched)):
        for name,val in zip(cv.WORLDS,cv.exact(views,w,s),strict=True):
            row[label+"_"+name] = float(val)
    return orders,row


def manifest(orders):
    return {k:[int(x) for x in v] for k,v in orders.items()}


def main(out:Path,threads:int):
    if (study.NBUY!=8 or base.RIDGE!=.25 or prior.STREAMS!=32 or
            prior.SEED!=2026121346 or split.SEED!=2026121222 or
            list(base.SOURCES.values())!=[636,458] or study.REPS!=tuple(range(1,21))):
        raise ValueError("Changed budget or split convention")
    data,_ = base.frozen_inputs()
    schedules,diagnostics = {},[]
    with threadpool_limits(limits=threads):
        for idx,(name,n) in enumerate(base.SOURCES.items()):
            frame = data.loc[data.source.eq(name)].reset_index(drop=True)
            # Upstream eligibility checks include completeness of the observed panel.
            # Remove all responses before constructing any design or covariances.
            menus = base.groups(frame,n)
            ids = study.identities(frame,menus)
            x = frame[source_swap.STRUCTURE].copy()
            if any(c in x for c in ("variant_y","parent_y","pred_delta","delta")):
                raise ValueError("A response reached design")
            sim = controls.parent_similarity(x,menus)
            full = base.design_matrix(x)
            grams = {k:v for k,v in features.kernels(x,full).items() if k in cv.WORLDS}
            frozen = []
            for i,(tag,test,pool) in enumerate(study.layouts(idx,name,menus,ids,[]),1):
                orders,details = freeze(tag,test,pool,menus,grams,sim,idx)
                bills = study._checked_orders(menus,test,pool,orders,ids,tag)
                if len(bills)!=len(ARMS)*study.NBUY:
                    raise ValueError("Incomplete purchase list")
                frozen.append(dict(rep=int(tag["rep"]),block=int(tag["block"]),
                    test=np.flatnonzero(test).tolist(),orders=manifest(orders)))
                diagnostics.append(details)
                if i%10==0:
                    print(f"B55 {name} {i}/100 folds frozen",flush=True)
            if len(frozen)!=100:
                raise ValueError("Missing fold")
            schedules[name] = dict(pair_ids=frame.pair_id.tolist(),folds=frozen)
            del grams,full,sim
    path = out/FROZEN
    split.write(path,schedules)
    pd.DataFrame(diagnostics).to_csv(out/REPORTS[0],index=False)
    status = dict(status="OK",folds=len(diagnostics),policies=len(ARMS),budget=16,
                  max_error=max(r["oracle_error"] for r in diagnostics),
                  different_dopt=sum(int(r["shared_dopt"]<8) for r in diagnostics))
    split.write(out/REPORTS[1],dict(**status,order_sha256=split.sha(path),worlds=list(cv.WORLDS),
                                  ridge=base.RIDGE,source_blobs=base.ARCHIVE,
                                  menu="Exact Gaussian binary or triple value. Uniform triple surrogate at four or more.",
                                  evaluation="All observed options. Equal weights over parents and over eight prefixes."))
    print("B_ORDERS_OK folds={folds} differs_from_dopt={different_dopt}".format(**status),flush=True)
    return status

