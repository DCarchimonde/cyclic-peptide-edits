"""B82. Retrospective cost of fixing two ordered D-opt pilot pairs.

Run only after B81. Query responses define hindsight minima here. Keep one
common order per fold, across all query parents and all eight prefixes.
No minimizing orders, response-conditioned proposals or identifiers leave
this diagnostic.
"""
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import coverage_challenge as split
import heldout_design as study
import pilot_orders as design
import policy_audit as old
import policy_features as feat
import policy_history as hist
import source_swap
import support_design as base

REPORTS = ("pilot_ceiling_folds.csv","pilot_ceiling_summary.csv","pilot_ceiling_status.json")
PRIMARY, BLIND = "conditional_swap","blind_swap"
ANCHORS = ("d_opt_binary","d_opt_exchange")
REALIZED = (PRIMARY,BLIND,*ANCHORS)
PILOT = 2
TOL = 1.e-7
MEANS = tuple(k+"_regret" for k in REALIZED) + (
    "best_d_opt_regret","full_hindsight_regret","restricted_hindsight_regret",
    "lock_in_gap","selection_gap","blind_selection_gap","full_gain_vs_best_d_opt",
    "restricted_gain_vs_best_d_opt","conditional_gain_vs_best_d_opt",
    "blind_gain_vs_best_d_opt","conditional_gain_vs_blind")


def fold(tag,test,pool,gram,menus,identity,y,data,frozen,prior):
    q = np.flatnonzero(test)
    orders = data["orders"]
    roots = data["controls"][:2]
    names = data["names"].tolist()
    where = {tuple(x):i for i,x in enumerate(orders)}
    if (len(q)!=prior.queries or len(orders)!=prior.actions or not np.array_equal(q,data["q"])
            or frozen["rep"]!=tag["rep"] or frozen["block"]!=tag["block"]
            or frozen["test"]!=q.tolist() or tuple(frozen["orders"])!=tuple(design.METHODS)
            or orders.shape!=(len(names),feat.K) or len(set(names))!=len(where)
            or len(where)!=len(orders) or not np.array_equal(orders[0],roots[0])
            or np.any(np.min(np.sum(orders[:,None,:]!=roots[None,:,:],axis=2),axis=1)>1)):
        raise ValueError("B68 and pilot fold or sampled action set mismatch")
    study._checked_orders(menus,test,pool,dict(zip(names,orders,strict=True)),identity,tag)
    accessible = np.all(orders[:,:PILOT]==roots[0,:PILOT],axis=1)
    chosen = {}
    for method in REALIZED:
        order = np.asarray(frozen["orders"][method])
        if order.shape!=(feat.K,) or order.dtype.kind not in "iu" or tuple(order) not in where:
            raise ValueError("Frozen order outside the B68 proposal set")
        chosen[method] = where[tuple(order)]
        if method in ANCHORS:
            if not np.array_equal(order,roots[ANCHORS.index(method)]):
                raise ValueError("Changed D-opt control")
        elif not accessible[chosen[method]]:
            raise ValueError("Policy changed the ordered two-pair pilot")

    # Savings and harm are measured against the first order at each prefix,
    # then averaged over the eight budgets and the fold's query parents.
    changes = hist.changes(gram,menus,y,q,orders).mean(axis=1)
    losses = old.greedy_loss(gram,y,menus,test,orders[0])-changes[:,0]+changes[:,1]
    if not np.isfinite(losses).all() or losses.min() < -TOL or changes[0].any():
        raise ArithmeticError("Invalid retrospective regret")
    full = float(losses.min())
    restricted = float(losses[accessible].min())
    best = min(float(losses[chosen[k]]) for k in ANCHORS)
    policy,blind = (float(losses[chosen[k]]) for k in (PRIMARY,BLIND))
    lock = restricted-full
    selection = policy-restricted
    blind_gap = blind-restricted
    if (min(lock,selection,blind_gap,best-full)<-TOL or
            abs((policy-best)-((full-best)+lock+selection))>1.e-10 or
            abs((blind-policy)-(blind_gap-selection))>1.e-10):
        raise ArithmeticError("Inconsistent opportunity decomposition")
    beats = losses < best-TOL
    return dict(**tag,queries=len(q),proposals=len(orders),accessible=int(accessible.sum()),
        exchange_accessible=bool(accessible[chosen[ANCHORS[1]]]),
        full_better_orders=int(beats.sum()),restricted_better_orders=int(beats[accessible].sum()),
        **{k+"_regret":float(losses[chosen[k]]) for k in REALIZED},
        best_d_opt_regret=best,full_hindsight_regret=full,restricted_hindsight_regret=restricted,
        lock_in_gap=lock,selection_gap=selection,blind_selection_gap=blind_gap,
        full_gain_vs_best_d_opt=best-full,restricted_gain_vs_best_d_opt=best-restricted,
        conditional_gain_vs_best_d_opt=best-policy,blind_gain_vs_best_d_opt=best-blind,
        conditional_gain_vs_blind=blind-policy)


def summarize(name,rows,reference):
    df = pd.DataFrame(rows)
    parents = base.SOURCES[name]
    if (len(df)!=100 or df.rep.nunique()!=20 or not df.groupby("rep").queries.sum().eq(parents).all()
            or df.duplicated(["rep","block"]).any() or (df.queries<=0).any()):
        raise ValueError("Missing pilot folds")
    means = {k:float(np.average(df[k],weights=df.queries)) for k in MEANS}
    # Recover all four B81 integrated means from the three paired comparisons.
    for control in REALIZED[1:]:
        row = reference.loc[(name,control)]
        a,b = means[PRIMARY+"_regret"],means[control+"_regret"]
        if row.parents!=parents or not np.allclose([a,b,a-b],
                [row.regret,row.control_regret,row.delta_regret],atol=1.e-9,rtol=0):
            raise ValueError("B81 integrated replay mismatch for "+name+" vs "+control)
    possible = df.full_better_orders>0
    retained = df.restricted_better_orders>0
    return dict(target=name,parents=parents,folds=len(df),proposals=int(df.proposals.sum()),
        accessible=int(df.accessible.sum()),exchange_accessible_folds=int(df.exchange_accessible.sum()),
        full_better_folds=int(possible.sum()),restricted_better_folds=int(retained.sum()),
        lost_opportunity_folds=int((possible & ~retained).sum()),
        restricted_worse_folds=int((df.restricted_gain_vs_best_d_opt < -TOL).sum()),
        conditional_better_folds=int((df.conditional_gain_vs_best_d_opt>TOL).sum()),
        blind_better_folds=int((df.blind_gain_vs_best_d_opt>TOL).sum()),
        lock_in_folds=int((df.lock_in_gap>TOL).sum()),selection_gap_folds=int((df.selection_gap>TOL).sum()),
        **means)


def main(out:Path,threads:int):
    info = json.loads((out/design.REPORTS[1]).read_bytes())
    path = out/design.FROZEN
    effects = out/"pilot_effects.csv"
    report = json.loads((out/"pilot_status.json").read_bytes())
    if (threads<1 or base.RIDGE!=.25 or feat.K!=study.NBUY or feat.K!=8 or feat.ANCHORS!=ANCHORS
            or design.PRIMARY!=PRIMARY or not set(REALIZED).issubset(design.METHODS)
            or info["status"]!="OK" or info["core_inputs"]!=base.ARCHIVE
            or info["methods"]!=list(design.METHODS) or info["plans_sha256"]!=split.sha(path)
            or report["status"]!="OK" or report["plan_sha256"]!=info["plans_sha256"]
            or report["sha256"][effects.name]!=split.sha(effects)):
        raise ValueError("Require intact B80 orders and completed B81 readout")
    plans = json.loads(path.read_bytes())
    table = pd.read_csv(effects,float_precision="round_trip")
    reference = table[table.budget.isna() & table.policy.eq(PRIMARY)].set_index(
        ["target","control"],verify_integrity=True)
    reports,manifest,folder,b63 = old.prior()
    decisions = pd.read_csv(io.BytesIO(reports["policy_decisions.csv"])).set_index(
        old.INDEX,verify_integrity=True)
    if (len(decisions)!=200 or set(plans)!=set(base.SOURCES) or len(plans)!=2
            or len(table)!=162 or len(reference)!=16):
        raise ValueError("Original studies or B81 comparison population changed")
    rows,summary = [],[]
    with threadpool_limits(limits=threads):
        for idx,(name,(frame,menus,ids)) in enumerate(feat.load_inputs().items()):
            if (plans[name]["pair_ids"]!=frame.pair_id.tolist() or
                    (b63 is not None and b63[name]["pair_ids"]!=plans[name]["pair_ids"])):
                raise ValueError("Pair ordering changed")
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            y = frame.variant_y.to_numpy(dtype=float)
            rng = np.random.default_rng(feat.SEED+idx)
            layouts = study.layouts(idx,name,menus,ids,[])
            subset = []
            for j,((tag,test,pool),frozen) in enumerate(zip(layouts,plans[name]["folds"],strict=True)):
                if folder is not None:
                    data = feat.get(folder,manifest,name,j)
                else:
                    data = feat.fold(gram,menus,test,pool,ids,tag,b63[name]["folds"][j],rng)
                key = tuple(tag[k] for k in old.INDEX)
                subset.append(fold(tag,test,pool,gram,menus,ids,y,data,frozen,decisions.loc[key]))
                if j%25==24:
                    print(f"B82 {name} {j+1}/100 retrospective folds",flush=True)
            del gram
            summary.append(summarize(name,subset,reference))
            rows.extend(subset)
    totals = {k:sum(x[k] for x in summary) for k in (
        "folds","proposals","accessible","full_better_folds","restricted_better_folds")}
    if (totals["folds"]!=200 or totals["proposals"]!=6110 or split.sha(path)!=info["plans_sha256"]
            or split.sha(effects)!=report["sha256"][effects.name]):
        raise ValueError("Changed B68 population or B81 readout")
    for filename,records in zip(REPORTS[:2],(rows,summary),strict=True):
        pd.DataFrame(records).to_csv(out/filename,index=False)
    result = dict(status="OK",replayed=len(summary)*len(REALIZED),**totals)
    split.write(out/REPORTS[-1],dict(**result,by_study=summary,pilot_pairs=PILOT,tolerance=TOL,
        plan_sha256=info["plans_sha256"],effects_sha256=report["sha256"][effects.name],
        source_pins=old.PINS,reused_features=folder is not None,
        sha256={f:split.sha(out/f) for f in REPORTS[:2]},
        scope="Post hoc only. Full and restricted minima and best D-opt all use held-out outcomes. "
              "Each uses one order per fold over all parents and eight budgets. Full covers only "
              "the B68 sampled orders. Restricted requires the first two greedy pairs in order. "
              "The better of two D-opt controls can be outside that subset. These hindsight "
              "bounds are optimistic, unavailable at deployment and cannot count as a policy win.",
        gaps="Lock-in = restricted minus full regret. Selection = conditional minus restricted. "
             "Their sum equals conditional minus full regret. Positive gain denotes lower regret. "
             "A better fold beats both D-opt controls by more than the tolerance.",
        weights="Within each study, weight mean regrets and gaps by query count, and count each "
                "fold once for frequencies. Repeated partitions share parents and measurements."))
    print("B_PILOT_CEILING_OK folds={folds} replayed={replayed}/8 accessible={accessible}/{proposals} "
          "full_better={full_better_folds} restricted_better={restricted_better_folds}".format(**result),
          flush=True)
    return result
