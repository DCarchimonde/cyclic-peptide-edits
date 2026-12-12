"""B36. Test a decision rule after measuring a fixed set of analogue pairs.

Keep the cold choice unless every single-pair deletion preserves the full
update's entire top set. All decisions are frozen before scoring the fold.
"""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import coverage_challenge as split
import heldout_design as study
import source_swap
import support_challenge as controls
import support_design as base
import cluster_review as audit

PRIMARY = ("query_trace_binary",16)
POLICIES = ("query_trace_binary","query_nearest_binary","cover_gap_binary","random_binary")
REF = "672eb14e540f202b5d8cc4ebdfbccf7721995684a42beb60b8596ea6c310eb42"
LEDGER = "switch_parents.csv.gz"
EPS = 1e-7


def reference():
    path = base.ROOT/"decision_transfer/kg_curves.csv"
    lf = path.read_bytes().replace(b"\r\n",b"\n")
    if REF not in {hashlib.sha256(raw).hexdigest() for raw in (lf,lf.replace(b"\n",b"\r\n"))}:
        raise ValueError("Restore the B32 kg_curves.csv archive")
    return pd.read_csv(path).set_index(["target","policy","budget"],verify_integrity=True)


def forecasts(gram,prior,q,left,paid):
    """One full residual kernel solve, all one-donor deletions, and a half update."""
    r = left+1
    cov = gram[np.ix_(left,left)]+gram[np.ix_(r,r)]-gram[np.ix_(left,r)]-gram[np.ix_(r,left)]
    cross = gram[np.ix_(q,left)]-gram[np.ix_(q,r)]
    residual = paid[:,0]-paid[:,1]-prior[left]+prior[r]
    k = len(left)
    system = cov+base.RIDGE*np.eye(k)
    beta = np.linalg.solve(system,residual)
    cold = prior[q]
    correction = cross@beta
    cols = [cold,cold+correction,cold+0.5*correction]
    for j in range(k):
        keep = np.arange(k)!=j
        cols.append(cold+cross[:,keep]@np.linalg.solve(system[np.ix_(keep,keep)],residual[keep]))
    scores = np.column_stack(cols)
    if not np.isfinite(scores).all():
        raise ValueError("Nonfinite revised choice")
    return scores


def freeze(view,scores):
    left = view.left.to_numpy()
    sizes = view["size"].to_numpy()
    top = np.maximum.reduceat(scores,left,axis=0)
    selected = np.isclose(scores,np.repeat(top,sizes,axis=0),atol=base.TOL,rtol=0.)
    winners = np.add.reduceat(selected.astype(int),left,axis=0)
    same = np.logical_and.reduceat(selected==selected[:,[1]],left,axis=0)
    flip = ~same[:,0]
    support = same[:,3:].sum(axis=1)
    stable = same[:,3:].all(axis=1)
    # The gap is a secondary comparator. Preserve true ties instead of breaking them.
    runner = np.maximum.reduceat(np.where(selected[:,1],-np.inf,scores[:,1]),left)
    gap = np.where(winners[:,1]==1,top[:,1]-runner,0.)
    return dict(changed=flip,stable=stable,agree=support,gap=gap,
                cold_tied=winners[:,0]>1,updated_tied=winners[:,1]>1)


def fold(menus,test,orders,gram,prior,measure,tag):
    view = menus.loc[test].reset_index(drop=True).copy()
    sizes = view["size"].to_numpy()
    q = np.flatnonzero(np.repeat(test,menus["size"].to_numpy()))
    view["left"] = np.cumsum(sizes)-sizes
    lefts = menus.left.to_numpy()
    core = view[study.KEYS].assign(**tag,options=sizes)
    plans = []
    for name,order in orders.items():
        left = lefts[order]
        for cap in study.BUDGETS:
            n = cap//2
            s = forecasts(gram,prior,q,left[:n],measure(left[:n]))
            frozen = freeze(view,s)
            plans.append((name,cap,s[:,:3],frozen))
    return q,view,core,plans


def score(args,y):
    q,view,core,plans = args
    values = y[q]
    parts = []
    for name,cap,s,frozen in plans:
        loss,hit = base.outcomes(values,s,view)
        tab = core.assign(policy=name,budget=cap,**frozen)
        for j,arm in enumerate(("cold","full","half")):
            tab[arm+"_loss"] = loss[:,j]
            tab[arm+"_hit"] = hit[:,j]
        for key in ("loss","hit"):
            tab["guard_"+key] = np.where(tab.stable,tab["full_"+key],tab["cold_"+key])
        if (tab.agree.gt(cap//2).any()
                or not np.allclose(loss[~tab.changed,0],loss[~tab.changed,1],rtol=0.,atol=EPS)
                or not np.array_equal(hit[~tab.changed,0],hit[~tab.changed,1])):
            raise ValueError("Identical choices have inconsistent scores")
        parts.append(tab)
    return pd.concat(parts,ignore_index=True)


def summarize(tab,source,ref,replay,report):
    for (name,cap),part in tab.groupby(["policy","budget"]):
        if (len(part)!=20*base.SOURCES[source] or part.duplicated(["rep","group_id"]).any()
                or part.groupby("group_id").size().ne(20).any()):
            raise ValueError("Changed B32 parents")
        tag = dict(target=source,policy=name,budget=int(cap),primary=(name,cap)==PRIMARY)
        result = dict(**tag,parents=base.SOURCES[source],proposed=float(part.changed.mean()),
                      accepted=float((part.changed & part.stable).mean()))
        for arm in ("cold","full","guard","half"):
            loss,hit = part[arm+"_loss"],part[arm+"_hit"]
            for metric,value in (("regret",loss.mean()),("hit",hit.mean()),("large_loss",loss.ge(audit.LARGE).mean())):
                result[arm+"_"+metric] = value
                if arm in ("cold","full"):
                    key = (source,name if arm=="full" else "cold",cap)
                    target = ref.at[key,metric]
                    replay.append(dict(**tag,arm=arm,metric=metric,expected=target,observed=value,
                                       match=bool(np.isclose(value,target,atol=EPS,rtol=0))))
        d = part.guard_loss-part.full_loss
        result.update(delta_vs_full=d.mean(),delta_vs_cold=(part.guard_loss-part.cold_loss).mean(),
                      lower_layouts=int(d.groupby(part.rep).mean().lt(-EPS).sum()))
        report.append(result)


def main(out:Path,threads:int):
    ref = reference()
    data,cold = base.frozen_inputs()
    tables,replay,report = [],[],[]
    with threadpool_limits(limits=threads):
        for idx,source in enumerate(base.SOURCES):
            frame = data.loc[data.source.eq(source)].reset_index(drop=True)
            menus = base.groups(frame,base.SOURCES[source])
            identity = study.identities(frame,menus)
            schedules = study.layouts(idx,source,menus,identity,[])
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            priors = frame[list(base.PRIORS)].to_numpy(float)
            prior = priors[:,1]
            y = frame.variant_y.to_numpy(float)
            base.verify_cold(menus,y,priors,cold)
            sim = controls.parent_similarity(frame,menus)
            parts = []
            for tag,test,pool in schedules:
                rng = np.random.default_rng([split.SEED,idx,tag["rep"],tag["block"],28])
                all_orders = study.plans(menus,test,pool,gram,prior,sim,rng)
                orders = {name:all_orders[name] for name in POLICIES}
                study._checked_orders(menus,test,pool,orders,identity,tag)
                # Each prefix uses only its own ordered observations. All orders
                # were fixed before any observation, including deletion checks.
                def measure(left):
                    return np.column_stack((y[left],y[left+1]))
                decisions = fold(menus,test,orders,gram,prior,measure,tag)
                parts.append(score(decisions,y))
                if len(parts)%20==0:
                    print(f"B36 {source} {len(parts)}/{len(schedules)} folds",flush=True)
            tab = pd.concat(parts,ignore_index=True)
            summarize(tab,source,ref,replay,report)
            tables.append(tab)
    ledger = pd.concat(tables,ignore_index=True)
    ledger.to_csv(out/LEDGER,index=False,compression="gzip")
    pd.DataFrame(replay).to_csv(out/"switch_replay.csv",index=False)
    summary = pd.DataFrame(report)
    summary.to_csv(out/"switch_summary.csv",index=False)
    passed = sum(int(r["match"]) for r in replay)
    ok = passed==len(replay)==144 and len(summary)==24 and summary.primary.sum()==2
    info = dict(status="OK" if ok else "REVIEW",checks=len(replay),replay=passed,policies=list(POLICIES),
                primary=list(PRIMARY),ledger_sha256=split.sha(out/LEDGER),
                lower=int(summary.loc[summary.primary,"delta_vs_full"].lt(-EPS).sum()) if ok else None)
    split.write(out/"switch_status.json",info)
    print("B_SWITCH_{status} replay={replay}/{checks} lower={lower}/2".format(**info),flush=True)
    return info
