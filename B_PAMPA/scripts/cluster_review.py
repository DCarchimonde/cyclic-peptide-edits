"""B_29. Paired uncertainty and decision losses on a common held-out population.

These are conditional cluster reweightings of the recorded forecasts. No measured
label is treated as a new observation just because its fold assignment changed.
"""
from pathlib import Path
import json

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import coverage_challenge as split
import heldout_design as design
from support_design import SOURCES

DRAWS = 5000
SEED = 2026121229
TOL = 1e-7
LARGE = np.log10(2.)
ID = ["target","parent_id","group_id","protocol_id","backbone_id"]
KEYS = ["rep","group_id"]
COLS = ["regret","hit","large_loss"]
BILLS = (4,8,16)


def check(out):
    meta = json.loads((out/"heldout_status.json").read_text(encoding="utf-8"))
    if meta["status"]!="OK" or meta["failed_blocks"] or meta["primary"]!=design.MAIN:
        raise ValueError("B_28 incomplete")
    for name in ("heldout_parents.csv.gz","heldout_summary.csv"):
        if split.sha(out/name)!=meta["sha256"][name]:
            raise ValueError("B_28 input changed")
    tab = pd.read_csv(out/"heldout_parents.csv.gz",dtype={k:str for k in ID},float_precision="round_trip")
    ref = pd.read_csv(out/"heldout_summary.csv").set_index(["target","budget","control"],verify_integrity=True)
    if (set(tab.target)!=set(SOURCES) or tab[ID].isna().any().any() or tab.options.lt(2).any()
            or not np.isfinite(tab[["loss","hit"]].to_numpy()).all()
            or not tab.hit.between(0,1).all() or tab.loss.lt(-TOL).any()):
        raise ValueError("Incomplete test table")
    return tab,ref


def arm(g,name,budget):
    f = g.loc[g.policy.eq(name) & g.budget.eq(budget)].set_index(KEYS,verify_integrity=True).sort_index()
    f["regret"] = f.loss
    # Event based on the decision's tie-averaged regret. This is not an assay measurement.
    f["large_loss"] = f.loss.ge(LARGE).astype(float)
    return f


def summarize(d,clusters,weights,tag,rows):
    group = d.groupby(clusters,sort=True)
    totals = group[COLS].sum()
    counts = group.size().reindex(totals.index).to_numpy(float)
    if len(counts)<2 or not np.all(counts>0) or weights.shape!=(DRAWS,len(counts)):
        raise ValueError("Incomplete cluster labels")
    summed = totals.to_numpy(float)
    avg = summed/counts[:,None]
    estimate = weights @ summed / (weights @ counts)[:,None]
    omitted = (summed.sum(axis=0)-summed)/(len(d)-counts)[:,None]
    lower,upper = np.quantile(estimate,[.025,.975],axis=0)
    for j,key in enumerate(COLS):
        rows.append(dict(**tag,endpoint=key,clusters=len(counts),parents=len(d),
                         delta=d[key].mean(),equal_cluster_delta=avg[:,j].mean(),
                         reweight_p025=lower[j],reweight_p975=upper[j],
                         omit_min=omitted[:,j].min(),omit_max=omitted[:,j].max(),
                         negative_clusters=int((avg[:,j] < -TOL).sum()),
                         positive_clusters=int((avg[:,j] > TOL).sum())))


def main(out:Path,threads:int):
    tab,ref = check(out)
    reports,breakdown,replay,curves = [],[],[],[]
    with threadpool_limits(limits=threads):
        for idx,(source,n) in enumerate(SOURCES.items()):
            g = tab.loc[tab.target.eq(source)]
            base = arm(g,"cold",16)
            if (len(base)!=20*n or set(base.index.get_level_values("rep"))!=set(range(1,21)) or
                    base.groupby(level="group_id").size().ne(20).any() or base.parent_id.nunique()!=n):
                raise ValueError("Each parent must appear in every layout")
            fixed = ["parent_id","protocol_id","backbone_id","options"]
            if base.groupby(level="group_id")[fixed].nunique().gt(1).any().any():
                raise ValueError("Parent metadata varies across layouts")
            parents = base.groupby(level="group_id")[fixed].first()
            boot = {}
            for k,label in enumerate(("protocol_id","backbone_id")):
                size = parents[label].nunique()
                rng = np.random.default_rng([SEED,idx,k])
                boot[label] = rng.multinomial(size,np.full(size,1./size),size=DRAWS).astype(float)
            for cap in BILLS:
                every = {}
                for name in design.POLICIES:
                    one = arm(g,name,cap)
                    if not base[fixed+["block"]].equals(one[fixed+["block"]]):
                        raise ValueError("Policy evaluations are not paired")
                    every[name] = one[COLS].groupby(level="group_id").mean().reindex(parents.index)
                    if not np.isfinite(every[name].to_numpy()).all():
                        raise ValueError("Missing policy metrics")
                    means = every[name].mean()
                    curves.append(dict(target=source,policy=name,budget=cap,paid=0 if name=="cold" else cap,
                                       parents=n,regret=means.regret,hit=means.hit,large_loss=means.large_loss))
                first = every[design.FOCAL]
                for name,other in every.items():
                    if name==design.FOCAL:
                        continue
                    diff = first-other
                    expected = ref.loc[(source,cap,name)]
                    tag = dict(target=source,budget=cap,policy=design.FOCAL,control=name,
                               primary=(cap==16 and name==design.MAIN))
                    for label in ("regret","hit"):
                        value = diff[label].mean()
                        truth = expected["delta_"+label]
                        replay.append(dict(**tag,metric=label,mean_of_parents=value,archived=truth,
                                           match=bool(np.isclose(value,truth,rtol=0,atol=TOL))))
                    for level,w in boot.items():
                        summarize(diff,parents[level],w,dict(**tag,cluster=level),reports)
                    if cap!=16:
                        continue
                    for stratum,flag in (("all",parents.options.ge(2)),("two",parents.options.eq(2)),
                                         ("three_plus",parents.options.ge(3))):
                        x = diff.loc[flag]
                        if len(x):
                            breakdown.append(dict(**tag,stratum=stratum,parents=len(x),
                                regret=first.loc[flag,"regret"].mean(),control_regret=other.loc[flag,"regret"].mean(),
                                delta_regret=x.regret.mean(),delta_hit=x.hit.mean(),delta_large_loss=x.large_loss.mean(),
                                parents_lower=int(x.regret.lt(-TOL).sum()),parents_higher=int(x.regret.gt(TOL).sum()),
                                parents_tied=int(x.regret.abs().le(TOL).sum())))
            print(f"B29 {source} cluster sensitivity finished for {n} parents",flush=True)
    checks = pd.DataFrame(replay)
    checks.to_csv(out/"cluster_replay.csv",index=False)
    pd.DataFrame(curves).to_csv(out/"cluster_curves.csv",index=False)
    pd.DataFrame(breakdown).to_csv(out/"cluster_strata.csv",index=False)
    raw = pd.DataFrame(reports)
    raw.to_csv(out/"cluster_effects.csv",index=False)
    main_rows = raw.loc[raw.primary & raw.endpoint.eq("regret") & raw.cluster.eq("protocol_id")]
    verified = int(checks.match.sum())
    ok = verified==len(checks)==96 and len(main_rows)==2
    result = dict(status="OK" if ok else "REVIEW",draws=DRAWS,seed=SEED,replay=verified,checks=len(checks),
                  parents=sum(SOURCES.values()),threshold=float(LARGE),
                  primary_upper_below_zero=int(main_rows.reweight_p975.lt(0).sum()) if ok else None)
    split.write(out/"cluster_status.json",dict(**result,
        method="Within each study, average 20 losses per parent. Resample whole evaluation clusters with replacement.",
        primary="Protocol-cluster reweighting for 16 variants, gap coverage minus query trace, regret.",
        secondary="Separate backbone reweighting. Large loss means tie-averaged log10 regret >= log10(2).",
        scope="Conditional on fixed predictions. Shared donor dependence, adaptive method choice, and new study uncertainty are not estimated."))
    print("B_CLUSTER_{status} replay={replay}/{checks} draws={draws}".format(**result),flush=True)
    return result

