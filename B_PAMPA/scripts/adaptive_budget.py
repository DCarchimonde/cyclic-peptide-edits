"""B_32. Precommitted versus sequential acquisition for the same held-out decisions.

Reproduce B_28 before interpreting the additional policies. Only the adaptive
policy receives outcomes while buying. Each method and fold has its own budget.
"""
from pathlib import Path
import hashlib

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import decision_value as kg
import heldout_design as study
import source_swap
import support_challenge as controls
import support_design as base

REFERENCE = "aab9391b40689803e4bbaea145b1e7db697d8b51d8c79cd47d247790027dc21a"
FIXED = "kg_fixed"
ADAPT = "kg_adaptive"
SEED = 2026121332
PRIMARY = (ADAPT, FIXED, 16)
EPS = 1e-7


def reference():
    path = base.ROOT/"heldout_transfer/heldout_summary.csv"
    raw = path.read_bytes().replace(b"\r\n",b"\n")
    if REFERENCE not in (hashlib.sha256(raw).hexdigest(),hashlib.sha256(raw.replace(b"\n",b"\r\n")).hexdigest()):
        raise ValueError("B_28 archive changed. Restore results/heldout_transfer from the ZIP.")
    return pd.read_csv(path).set_index(["target","budget","control"],verify_integrity=True)


def proposal(menus,tag,test,pool,identity,gram,prior,sim,y):
    seed = [split.SEED,list(base.SOURCES).index(tag["target"]),tag["rep"],tag["block"],28]
    orders = study.plans(menus,test,pool,gram,prior,sim,np.random.default_rng(seed))
    fixed,adaptive = [],[]
    orders[FIXED] = kg.order_fixed(menus,test,pool,gram,prior,trace=fixed)
    allowed = set(pool)
    seen,opened = set(),[]
    def observe(k):
        if k not in allowed or test[k] or len(opened)>=8 or menus.at[k,"size"]!=2:
            raise ValueError("Outside the fixed purchase pool")
        bb = menus.at[k,"backbone_id"]
        if bb in seen:
            raise ValueError("A calibration backbone was requested twice")
        seen.add(bb)
        opened.append(k)
        left = int(menus.at[k,"left"])
        return y[left:left+2].copy()
    orders[ADAPT] = kg.order_adaptive(menus,test,pool,gram,prior,observe,trace=adaptive)
    if (len(opened)!=8 or not np.array_equal(opened,orders[ADAPT])
            or orders[ADAPT][0]!=orders[FIXED][0] or len(fixed)!=8 or len(adaptive)!=8):
        raise ValueError("Inconsistent before/after observation history")
    checks = study._checked_orders(menus,test,pool,orders,identity,tag)
    steps = []
    for i,(pre,post) in enumerate(zip(fixed,adaptive,strict=True),1):
        if (pre["menu_index"]!=orders[FIXED][i-1] or post["menu_index"]!=orders[ADAPT][i-1]
                or pre["step"]!=i or post["step"]!=i):
            raise ValueError("Incorrect purchase prefix")
        steps.append(dict(**tag,step=i,paid=2*i,coincident=pre["menu_index"]==post["menu_index"],
                          same_prefix=np.array_equal(orders[FIXED][:i],orders[ADAPT][:i]),
                          shared_menus=len(set(orders[FIXED][:i]).intersection(orders[ADAPT][:i])),
                          gain_fixed=pre["expected_gain"],gain_adaptive=post["expected_gain"]))
    return orders,checks,steps


def summarize(table,source,idx,archive,replay,reports,weights,curves):
    base_rows = table.loc[table.policy.isin(study.POLICIES)]
    for row in study.summarize(base_rows,source):
        key = (source,row["budget"],row["control"])
        ref = archive.loc[key]
        for field in ("regret","control_regret","hit","control_hit","delta_regret","delta_hit"):
            replay.append(dict(target=source,budget=key[1],control=key[2],metric=field,
                               expected=ref[field],observed=row[field],
                               match=np.isclose(row[field],ref[field],atol=EPS,rtol=0)))
    ref = audit.arm(table,"cold",16)
    keys = ["parent_id","protocol_id","backbone_id","options","block"]
    parents = ref.groupby(level="group_id")[keys[:-1]].first()
    if len(parents)!=base.SOURCES[source] or len(ref)!=20*len(parents):
        raise ValueError("Test parent set changed")
    samples = {}
    for k,cluster in enumerate(("protocol_id","backbone_id")):
        n = parents[cluster].nunique()
        rng = np.random.default_rng([SEED,idx,k])
        samples[cluster] = rng.multinomial(n,np.full(n,1/n),size=audit.DRAWS).astype(float)

    for cap in study.BUDGETS:
        arms = {}
        for name in (ADAPT,FIXED,*study.POLICIES):
            rows = audit.arm(table,name,cap)
            if not ref[keys].equals(rows[keys]):
                raise ValueError("Unpaired policy outputs")
            arms[name] = rows[audit.COLS]
            m = arms[name].mean()
            curves.append(dict(target=source,policy=name,budget=cap,paid=cap if name!="cold" else 0,
                               parents=len(parents),regret=m.regret,hit=m.hit,large_loss=m.large_loss))
        for chosen in (ADAPT,FIXED):
            for control,b in arms.items():
                if control==chosen or control==ADAPT:
                    continue
                a = arms[chosen]
                delta = a-b
                d = delta.groupby(level="group_id").mean().reindex(parents.index)
                reps = delta.groupby(level="rep").mean()
                if len(reps)!=20 or not np.isfinite(d.to_numpy()).all():
                    raise ValueError("Incomplete KG comparisons")
                tag = dict(target=source,budget=cap,policy=chosen,control=control,
                           primary=(chosen,control,cap)==PRIMARY)
                reports.append(dict(**tag,parents=len(d),layouts=len(reps),
                    regret=a.regret.mean(),control_regret=b.regret.mean(),delta_regret=d.regret.mean(),
                    hit=a.hit.mean(),control_hit=b.hit.mean(),delta_hit=d.hit.mean(),
                    delta_large_loss=d.large_loss.mean(),lower_repeats=int(reps.regret.lt(-EPS).sum()),
                    parents_better=int(d.regret.lt(-EPS).sum()),parents_worse=int(d.regret.gt(EPS).sum()),
                    equal_library_delta=d.regret.groupby(parents.protocol_id).mean().mean()))
                if cap==16:
                    for cluster,w in samples.items():
                        audit.summarize(d,parents[cluster],w,dict(**tag,cluster=cluster),weights)


def main(out:Path,threads:int):
    archive = reference()
    data,cold = base.frozen_inputs()
    bills,history,replay,report,weights,curves,all_rows = [],[],[],[],[],[],[]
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
                orders,paid,steps = proposal(menus,tag,test,pool,identity,gram,prior,sim,y)
                bills.extend(paid)
                history.extend(steps)
                # No evaluation score is returned to the planner.
                parts.append(study.evaluate(menus,test,orders,gram,prior,y,tag))
                if len(parts)%10==0:
                    print(f"B32 {source} {len(parts)}/{len(schedules)} folds",flush=True)
            table = pd.concat(parts,ignore_index=True)
            summarize(table,source,idx,archive,replay,report,weights,curves)
            all_rows.append(table)
            del gram,parts,table
    hist = pd.DataFrame(history)
    if len(hist)!=1600 or hist.duplicated(["target","rep","block","step"]).any():
        raise ValueError("Unexpected number of KG purchase steps")
    hist.groupby(["target","step","paid"])[["coincident","same_prefix","shared_menus","gain_fixed",
        "gain_adaptive"]].mean().to_csv(out/"kg_overlap.csv")
    checked = pd.DataFrame(replay)
    checked.to_csv(out/"kg_replay.csv",index=False)
    results = pd.DataFrame(report)
    results.to_csv(out/"kg_summary.csv",index=False)
    pd.DataFrame(curves).to_csv(out/"kg_curves.csv",index=False)
    pd.DataFrame(weights).to_csv(out/"kg_clusters.csv",index=False)
    pd.DataFrame(bills).to_csv(out/"kg_purchases.csv.gz",index=False,compression="gzip")
    pd.concat(all_rows,ignore_index=True).to_csv(out/"kg_parents.csv.gz",index=False,compression="gzip")
    main_rows = results.loc[results.primary]
    ok = len(main_rows)==2 and len(checked)==288 and checked.match.all()
    status = dict(status="OK" if ok else "REVIEW",replay=int(checked.match.sum()),checks=len(checked),
                  folds=len(hist)//8,orders=len(bills)//8,primary=list(PRIMARY),
                  lower=int(main_rows.delta_regret.lt(-EPS).sum()) if ok else None,
                  sha256={n:split.sha(out/n) for n in ("kg_parents.csv.gz","kg_purchases.csv.gz","kg_summary.csv")})
    split.write(out/"kg_status.json",status)
    print("B_KG_{status} replay={replay}/{checks} lower_vs_fixed={lower}/2".format(**status),flush=True)
    return status

