"""B_21. Can the measurements that resolve some menus also help the remaining parents?"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import helmert, block_diag
from threadpoolctl import threadpool_limits

import decision_budget as old
import query_design
import source_swap
import support_challenge as challenge
import support_design as base

ARCHIVE = base.ROOT / "budget_comparison/budget_curve.csv"
POLICIES = ("direct_margin", "direct_random", "cover_gap")
MODES = ("direct_only", "reuse_residual", "reuse_zero", "flat_donor")
CAPS = old.CAPS
FOCUS = 16


def coverage_plan(gram, prior, sizes, starts, backbones, cap):
    """A structure-only design weighted by ambiguity, including each purchased decision."""
    pairs = [np.argsort(-prior[i:i+n], kind="stable")[:2]+i for i,n in zip(starts,sizes)]
    u,v = np.asarray(pairs).T
    cov = query_design.contrast_kernel(gram,u,v,u,v)
    var = np.maximum(np.diag(cov),0.)
    denom = var[:,None]*(var[None,:]+base.RIDGE)
    affinity = np.divide(cov**2,denom,out=np.zeros_like(cov),where=denom>1e-14)
    affinity[backbones[:,None]==backbones[None,:]] = 0.
    np.fill_diagonal(affinity,1.)
    ambiguity = 1/(1+(prior[u]-prior[v])**2/base.RIDGE)
    chosen, spent = [],0
    covered = np.zeros(len(sizes))
    while True:
        ok = sizes+spent <= cap
        ok[chosen] = False
        if not ok.any():
            break
        gains = (ambiguity @ np.maximum(affinity-covered[:,None],0.))/sizes
        k = int(np.argmax(np.where(ok,gains,-np.inf)))
        chosen.append(k)
        spent += int(sizes[k])
        covered = np.maximum(covered,affinity[:,k])
    return np.asarray(chosen,dtype=int),spent


def reuse(gram, prior, counts, starts, bb, chosen, observed):
    # observed is a dict keyed ONLY by purchased menus. Distinct query backbones
    # can use different supports. Every option on a query backbone is excluded.
    labels = np.repeat(np.arange(len(counts)), counts)
    scores = np.repeat(prior[:,None],len(MODES),axis=1)
    measured = np.zeros(len(counts),dtype=bool)
    measured[chosen] = True
    for k in chosen:
        scores[labels==k] = observed[k][:,None]
    supported = np.zeros(len(counts),dtype=bool)
    groups = {}
    for i in np.flatnonzero(~measured):
        key = tuple(k for k in chosen if bb[k]!=bb[i])
        groups.setdefault(key,[]).append(i)
    for support, pending in groups.items():
        if not support:
            continue
        if set(bb[pending]) & {bb[k] for k in support}:
            raise ValueError("Support crossed a held-out backbone")
        supported[pending] = True
        q = np.flatnonzero(np.isin(labels,pending))
        index = np.concatenate([np.arange(starts[k],starts[k]+counts[k]) for k in support])
        if np.intersect1d(q,index).size:
            raise ValueError("Answer leakage")
        # Center within each measured parent. sqrt(2) makes a two-site block [1, -1].
        h = np.sqrt(2.)*block_diag(*(helmert(int(counts[k]),full=False) for k in support))
        values = np.concatenate([observed[k] for k in support])
        cross = gram[np.ix_(q,index)] @ h.T
        system = h @ gram[np.ix_(index,index)] @ h.T + base.RIDGE*np.eye(len(h))
        rhs = h @ np.column_stack([values-prior[index],values])
        update = cross @ np.linalg.solve(system,rhs)
        scores[q,1] = prior[q]+update[:,0]
        scores[q,2] = update[:,1]
        # Replace each measured menu by its own mean for transfer only.
        # H annihilates such block constants. This is prior shrinkage without label direction.
        scores[q,3] = prior[q]+update[:,0]-update[:,1]
    return scores,measured,supported


def calculate(source_index, source, frame, frozen, out):
    panels = base.groups(frame,base.SOURCES[source])
    y = frame.variant_y.to_numpy(float)
    priors = frame[list(base.PRIORS)].to_numpy(float)
    base.verify_cold(panels,y,priors,frozen)
    prior = priors[:,1]
    gram = base.design_matrix(frame[source_swap.STRUCTURE])
    block,_ = old.layout(panels,"shared")
    site_blocks = np.repeat(block,panels["size"].to_numpy())
    pieces, bills = [],[]
    for fold in np.unique(block):
        idx = np.flatnonzero(block==fold)
        q = np.flatnonzero(site_blocks==fold)
        view = panels.iloc[idx].reset_index(drop=True).copy()
        sizes = view["size"].to_numpy()
        starts = np.cumsum(sizes)-sizes
        view["left"] = starts
        backbones = view.backbone_id.to_numpy()
        names = view.group_id.to_numpy()
        kernel, initial = gram[np.ix_(q,q)], prior[q]
        if len(q)!=sizes.sum():
            raise ValueError("Mismatched query slices")
        # Freeze ALL plans for this block before looking up any measured response.
        fixed = {cap:coverage_plan(kernel,initial,sizes,starts,backbones,cap) for cap in CAPS}
        plans = {}
        for rep in range(base.REPEATS):
            rng = np.random.default_rng([challenge.NEW_SEED,190,source_index,rep,int(fold),1])
            orders = old.direct_orders(initial,starts,sizes,rng)
            for cap in CAPS:
                for m,order in orders.items():
                    plans[m,cap,rep] = old.buy(order,sizes,cap)
                plans["cover_gap",cap,rep] = fixed[cap]
        answers = y[q]
        for policy in POLICIES:
            for cap in CAPS:
                draws, memo = [],{}
                for rep in range(base.REPEATS):
                    chosen,spent = plans[policy,cap,rep]
                    if (len(set(chosen))!=len(chosen) or sizes[chosen].sum()!=spent or spent>cap
                            or (sizes.sum()>=cap and spent==0 and sizes.min()<=cap)):
                        raise ValueError("Spending error")
                    bills.append(dict(target=source,block=int(fold),policy=policy,budget=cap,repeat=rep,
                                      spent=spent,bought="|".join(map(str,names[chosen]))))
                    key = tuple(chosen)
                    if key not in memo:
                        measured_y = {k:answers[starts[k]:starts[k]+sizes[k]].copy() for k in chosen}
                        forecasts,seen,eligible = reuse(kernel,initial,sizes,starts,backbones,chosen,measured_y)
                        losses,hits = base.outcomes(answers,forecasts,view)
                        if (np.abs(losses[seen])>base.TOL).any() or (hits[seen]<1-base.TOL).any():
                            raise ArithmeticError("Measured optima not recovered")
                        memo[key] = np.column_stack([losses,hits,seen,eligible])
                    draws.append(memo[key])
                arr = np.stack(draws)
                if len(arr)!=base.REPEATS:
                    raise ValueError("Incomplete repeats")
                p = view[["group_id","protocol_id","backbone_id"]].copy()
                p = p.assign(target=source,block=int(fold),budget=cap,policy=policy,options=sizes,
                             measured=arr[:,:,-2].mean(0),supported=arr[:,:,-1].mean(0))
                for i,mode in enumerate(MODES):
                    p["loss_"+mode] = arr[:,:,i].mean(0)
                    p["hit_"+mode] = arr[:,:,len(MODES)+i].mean(0)
                pieces.append(p)
        print(f"B_21 {source} block {fold+1}/5 finished",flush=True)
    pd.DataFrame(bills).to_csv(out/f"{source}_menu_choices.csv.gz",index=False)
    return pd.concat(pieces,ignore_index=True)


def describe(p, mode):
    measured = p.measured.sum()
    left = len(p)-measured
    if left <= 0:
        raise ValueError("No remaining menus")
    loss = p["loss_"+mode]
    hits = p["hit_"+mode]
    delta = loss-p.loss_direct_only
    # The paid menus are scored identically in every arm, including ties.
    # Aggregate over parent x repeat before dividing by unmeasured mass.
    return dict(parents=len(p),blocks=p.block.nunique(),
                mean_spent=float(p.measured @ p.options / p.block.nunique()),
                measured_fraction=p.measured.mean(), mean_remaining=left,
                eligible_fraction=p.supported.sum()/left,
                regret=loss.mean(),hit=hits.mean(),regret_remaining=loss.sum()/left,
                hit_remaining=(hits.sum()-measured)/left,
                delta_remaining=delta.sum()/left,delta_hit_remaining=(hits-p.hit_direct_only).sum()/left,
                delta_all=delta.mean(),delta_hit_all=(hits-p.hit_direct_only).mean(),
                vs_flat_remaining=(loss-p.loss_flat_donor).sum()/left,
                improved_mean=int((delta < -base.TOL).sum()),
                worsened_mean=int((delta > base.TOL).sum()))


def summarize(table, out):
    ref = pd.read_csv(ARCHIVE)
    ref = ref.loc[ref.scenario.eq("shared")].set_index(["target","method","budget"],verify_integrity=True)
    rows, blocks, checks = [],[],[]
    for (source,policy,budget),p in table.groupby(["target","policy","budget"],sort=True):
        if (len(p)!=base.SOURCES[source] or p.group_id.duplicated().any() or p.block.nunique()!=5
                or (p.measured+p.supported>1+1e-10).any()):
            raise ValueError("Parent accounting failed")
        for mode in MODES:
            tag = dict(target=source,policy=policy,budget=budget,mode=mode,
                       primary=policy=="direct_margin" and budget==FOCUS and mode=="reuse_residual")
            metrics = describe(p,mode)
            # Full-budget policy comparisons use ALL menus, never just the leftovers.
            for other in ("frozen","query_trace","query_nearest","contrast_d_opt"):
                val = float(ref.at[(source,other,budget),"regret"])
                metrics["delta_all_vs_"+other] = metrics["regret"]-val
            drops = []
            for fold,g in p.groupby("block"):
                line = describe(g,mode)
                if line["mean_spent"]>budget+1e-9:
                    raise ValueError("Block exceeds its measurement cap")
                drop = describe(p.loc[p.block.ne(fold)],mode)["delta_remaining"]
                drops.append(drop)
                blocks.append(dict(**tag,block=fold,**line,omit_block_delta=drop))
            rows.append(dict(**tag,**metrics,omit_min=min(drops),omit_max=max(drops),
                             lower=metrics["delta_remaining"] < -base.TOL))
            if policy!="cover_gap" and mode=="direct_only":
                for col in ("regret","hit","measured_fraction","mean_spent"):
                    val = float(ref.at[(source,policy,budget),col])
                    actual = metrics[col]
                    checks.append(dict(target=source,policy=policy,budget=budget,metric=col,
                                       expected=val,observed=actual,
                                       match=bool(np.isclose(actual,val,atol=1e-7,rtol=0))))
    result = pd.DataFrame(rows)
    result.to_csv(out/"reuse_summary.csv",index=False)
    pd.DataFrame(blocks).to_csv(out/"reuse_blocks.csv",index=False)
    replay = pd.DataFrame(checks)
    replay.to_csv(out/"reuse_replay.csv",index=False)
    primary = result.loc[result.primary]
    if len(primary)!=len(base.SOURCES) or len(replay)!=80:
        raise ValueError("Missing primary comparisons or replay checks")
    return dict(status="OK" if replay.match.all() else "REVIEW",replay=int(replay.match.sum()),
                checks=len(replay),parents=sum(base.SOURCES.values()),primary_budget=FOCUS,
                primary_sources=len(primary),lower=int(primary.lower.sum()) if replay.match.all() else None)


def main(out: Path, threads: int):
    out.mkdir(parents=True,exist_ok=True)
    with threadpool_limits(limits=threads):
        data, frozen = base.frozen_inputs()
        tables = []
        for idx,source in enumerate(base.SOURCES):
            frame = data.loc[data.source.eq(source)].reset_index(drop=True)
            tables.append(calculate(idx,source,frame,frozen,out))
        table = pd.concat(tables,ignore_index=True)
        table.to_csv(out/"reuse_parents.csv.gz",index=False)
        stats = summarize(table,out)
    print("B_REUSE_{status} replay={replay}/{checks} parents={parents} lower={lower}/{primary_sources}".format(**stats),
          flush=True)
    return stats

