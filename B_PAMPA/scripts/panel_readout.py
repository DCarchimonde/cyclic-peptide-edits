"""B76. Score locked, nested molecule purchases with a common within-parent decoder.

Check three D-opt controls including a matched opportunity set. Report the
separate comparison to pair-only purchases under the proposed criterion.
Intervals condition on the chosen schedules and available studies.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import decision_compare as review
import panel_orders as design
import panel_geometry as geom
import heldout_design as study
import source_swap
import support_design as base

REPORTS = ("panel_effects.csv","panel_intervals.csv","panel_costs.csv",
           "panel_replay.csv","panel_coverage.csv","panel_status.json")
PIN = "83cf13618f14c08f51631a70d13c4d0551cfbb1e553efd589a961f94b76d7c0b"
REQUIRED = ("d_opt_binary","d_opt_exchange","volume_panels")
REUSE = "projected_pairs"
REPLAY = ("learned_swap","d_opt_binary","d_opt_exchange","query_trace_binary")
EXTRA = (("volume_panels","volume_pairs"),("volume_pairs","d_opt_exchange"),
         ("projected_binary","d_opt_binary"),("projected_binary","d_opt_exchange"),
         ("projected_pairs","volume_pairs"),("volume_panels","d_opt_binary"),
         ("volume_panels","d_opt_exchange"),("projected_pairs","projected_binary"))
METHODS = design.METHODS
GRID = review.GRID
END = review.ENDPOINTS


def load_reference():
    p = base.ROOT/"policy_review/policy_effects.csv"
    lf = p.read_bytes().replace(b"\r\n",b"\n")
    if PIN not in {hashlib.sha256(b).hexdigest() for b in (lf,lf.replace(b"\n",b"\r\n"))}:
        raise ValueError("Restore B71 policy_effects.csv")
    frame = pd.read_csv(p,float_precision="round_trip")
    ref = frame[frame.budget.notna() & frame.policy.eq("learned_swap")].set_index(
        ["target","control","budget"],verify_integrity=True)
    if len(frame)!=144 or len(ref)!=112 or set(ref.index.get_level_values("target"))!=set(base.SOURCES):
        raise ValueError("Incomplete B71 reference")
    return ref


def decode(gram,y,q,rows,owners):
    """Remove one free intercept per purchased parent and use only paid labels."""
    group = owners[rows]
    same = group[:,None]==group[None,:]
    sizes = same.sum(axis=1)
    rank = len(rows)-len(np.unique(group))
    h = np.asarray(geom.contrast(rows,owners),dtype=float)
    centered = np.eye(len(rows))-same/sizes[:,None]
    if (np.min(sizes)<2 or h.shape!=(rank,len(rows))
            or not np.allclose(h.T@h,2.*centered,atol=1.e-10,rtol=0)):
        raise ValueError("Unexpected within-parent contrast operator")
    paid = y[rows]
    observed = h@paid
    # Offsets may differ by parent. The predicted scores should be invariant.
    shift = np.sin(group.astype(float)+.5)
    if not np.allclose(observed,h@(paid+shift),atol=1.e-10,rtol=0):
        raise ArithmeticError("Parent-specific offsets affect measured contrasts")
    system = h@gram[np.ix_(rows,rows)]@h.T + base.RIDGE*np.eye(rank)
    pred = gram[np.ix_(q,rows)]@h.T@np.linalg.solve(system,observed)
    if np.max(sizes)==2:
        a,b = rows[np.argsort(group,kind="stable")].reshape(-1,2).T
        cross = gram[np.ix_(q,a)]-gram[np.ix_(q,b)]
        cov = (gram[np.ix_(a,a)]-gram[np.ix_(a,b)]-
               gram[np.ix_(b,a)]+gram[np.ix_(b,b)])
        other = cross@np.linalg.solve(cov+base.RIDGE*np.eye(len(a)),y[a]-y[b])
        if not np.allclose(pred,other,atol=1.e-9,rtol=0):
            raise ArithmeticError("Pair-only score disagrees with direct differences")
    return pred,rank


def score(gram,y,menus,test,orders,tag,coverage):
    sizes = menus["size"].to_numpy()
    owners = np.repeat(np.arange(len(menus)),sizes)
    q = np.flatnonzero(np.repeat(test,sizes))
    view = menus.loc[test].reset_index(drop=True).copy()
    view["left"] = np.cumsum(sizes[test])-sizes[test]
    batch = []
    for method in METHODS:
        for cost in GRID:
            rows = orders[method][:cost]
            if test[owners[rows]].any() or len(np.unique(rows))!=cost:
                raise ValueError("A held-out or repeated row was purchased")
            pred,rank = decode(gram,y,q,rows,owners)
            batch.append(pred)
            menus_paid,count = np.unique(owners[rows],return_counts=True)
            if method not in (design.PRIMARY,"volume_panels") and np.max(count)>2:
                raise ValueError("Pair-only design extended a parent")
            coverage.append(dict(**tag,policy=method,budget=cost,queries=len(view),
                paid_parents=len(count),from_larger_menus=int((sizes[menus_paid]>2).sum()),
                extended_parents=int((count>2).sum()),extra_molecules=int((count-2).sum()),
                largest_paid_menu=int(count.max()),contrasts=rank,extra_contrasts=rank-cost//2,
                different_from_projected_pairs=not np.array_equal(np.sort(rows),np.sort(orders[REUSE][:cost]))))
    loss,hit = base.outcomes(y[q],np.column_stack(batch),view)
    return np.stack((loss,hit,loss>=audit.LARGE),axis=-1).reshape(len(view),len(METHODS),len(GRID),3)


def replay(name,values,ref,rows):
    mean = values.mean(axis=(0,1))
    for method in design.CONTROLS:
        first = method=="learned_swap"
        key = "d_opt_binary" if first else method
        for j,budget in enumerate(GRID):
            old = ref.loc[(name,key,budget)]
            for k,end in enumerate(END):
                x = float(mean[METHODS.index(method),j,k])
                y = float(old[("" if first else "control_")+end])
                rows.append(dict(target=name,method=method,budget=budget,endpoint=end,
                                 old=y,current=x,match=abs(x-y)<=audit.TOL))


def compare(name,index,menus,values,effects,bands,costs):
    # Joint reweighting keeps all methods, costs and repeated partitions together.
    grouping = {key:review.weights(menus[key],index,j) for j,key in enumerate(review.CLUSTERS)}
    checks = {}
    means = values.mean(axis=0)
    by_parent = np.concatenate((means,means.mean(axis=2,keepdims=True)),axis=2)
    comparisons = [(design.PRIMARY,m) for m in METHODS if m!=design.PRIMARY]
    comparisons.extend(EXTRA)
    for method,control in comparisons:
        required = method==design.PRIMARY and control in REQUIRED
        a,b = METHODS.index(method),METHODS.index(control)
        raw = values[:,:,a]-values[:,:,b]
        d = by_parent[:,a]-by_parent[:,b]
        layout = raw.mean(axis=1)
        layout = np.concatenate((layout,layout.mean(axis=1,keepdims=True)),axis=1)
        if not np.allclose(layout.mean(axis=0),d.mean(axis=0),rtol=0,atol=1.e-9):
            raise ValueError("Different layout and parent denominators")
        tags = []
        for j,cost in enumerate((*GRID,None)):
            tag = dict(target=name,policy=method,control=control,budget=cost,integrated=cost is None,
                       parents=len(menus),primary_pair=required)
            tags.append(tag)
            row = dict(**tag,lower_layouts=int((layout[:,j,0] < -audit.TOL).sum()),
                       higher_layouts=int((layout[:,j,0] > audit.TOL).sum()),
                       lower_parents=int((d[:,j,0] < -audit.TOL).sum()),
                       higher_parents=int((d[:,j,0] > audit.TOL).sum()))
            for k,field in enumerate(END):
                row[field] = by_parent[:,a,j,k].mean()
                row["control_"+field] = by_parent[:,b,j,k].mean()
                row["delta_"+field] = d[:,j,k].mean()
            effects.append(row)
        if control in (*REQUIRED,REUSE,"volume_pairs"):
            for label,idx in (("all",np.ones(len(menus),bool)),("binary",menus["size"].eq(2).to_numpy()),
                              ("three_plus",menus["size"].gt(2).to_numpy())):
                if not idx.any():
                    continue
                diff = raw[:,idx,:,0]
                gain = np.maximum(-diff,0)
                harm = np.maximum(diff,0)
                pos = diff>audit.TOL
                neg = diff < -audit.TOL
                if abs(harm.mean()-gain.mean()-d[idx,-1,0].mean())>1.e-10:
                    raise ArithmeticError("Cost decomposition failed")
                costs.append(dict(target=name,policy=method,control=control,menu=label,parents=idx.sum(),
                    decisions=diff.size,improved_fraction=neg.mean(),worsened_fraction=pos.mean(),
                    mean_improvement=gain[neg].mean() if neg.any() else None,
                    mean_deterioration=harm[pos].mean() if pos.any() else None,
                    saved_per_decision=gain.mean(),lost_per_decision=harm.mean(),
                    net_regret_change=diff.mean(),delta_large_loss=raw[:,idx,:,2].mean()))
        results = {k:review.intervals(tags,d,w,k,bands) for k,w in grouping.items()}
        if method==design.PRIMARY and control in (*REQUIRED,REUSE):
            p,bk = results["protocol_id"],results["backbone_id"]
            checks[control] = dict(delta=p["delta"],upper=p["upper"],protocol_equal=p["equal"],
                 backbone_equal=bk["equal"],support=bool(p["delta"] < -audit.TOL and p["upper"]<0
                                                       and max(p["equal"],bk["equal"])<0))
    return checks


def main(out:Path,threads:int):
    info = json.loads((out/design.REPORTS[1]).read_bytes())
    path = out/design.FROZEN
    if (design.PRIMARY!="projected_panels" or tuple(design.CONTROLS)!=REPLAY
            or tuple(METHODS)!=(design.PRIMARY,REUSE,"projected_binary","volume_pairs","volume_panels",*REPLAY)
            or base.SOURCES!=review.COUNTS or tuple(study.REPS)!=review.REPS or study.NBUY!=8
            or base.RIDGE!=0.25 or audit.TOL!=1.e-7 or tuple(review.CLUSTERS)!=("protocol_id","backbone_id")
            or info["status"]!="OK" or split.sha(path)!=info["plans_sha256"] or info["core_inputs"]!=base.ARCHIVE
            or info["methods"]!=list(METHODS) or tuple(END)!=("regret","hit","large_loss")
            or audit.DRAWS!=5000 or list(GRID)!=list(range(2,17,2))):
        raise ValueError("Design or comparison protocol changed")
    plan = json.loads(path.read_bytes())
    if set(plan)!=set(base.SOURCES):
        raise ValueError("Missing or unexpected study in the frozen schedule")
    tables,_ = base.frozen_inputs()
    ref = load_reference()
    coverage = []
    ledgers,checks = {},{}
    replays,effects,bands,costs = [],[],[],[]
    with threadpool_limits(limits=threads):
        for index,(name,n) in enumerate(base.SOURCES.items()):
            frame = tables.loc[tables.source.eq(name)].reset_index(drop=True)
            menus = base.groups(frame,n)
            ids = study.identities(frame,menus)
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            values = np.full((20,n,len(METHODS),8,3),np.nan)
            y = frame.variant_y.to_numpy(float)
            if plan[name]["pair_ids"]!=frame.pair_id.tolist() or len(plan[name]["folds"])!=100:
                raise ValueError("Row order mismatch")
            folds = study.layouts(index,name,menus,ids,[])
            for i,((tag,test,pool),frozen) in enumerate(zip(folds,plan[name]["folds"],strict=True),1):
                rep = tag["rep"]-1
                if (frozen["test"]!=np.flatnonzero(test).tolist() or frozen["rep"]!=rep+1
                        or frozen["block"]!=tag["block"] or tuple(frozen["orders"])!=METHODS
                        or not np.isnan(values[rep,test]).all()):
                    raise ValueError("Frozen membership or order changed")
                orders = {k:np.asarray(v) for k,v in frozen["orders"].items()}
                if any(x.shape!=(max(GRID),) or x.dtype.kind not in "ui" or
                       np.any(x<0) or np.any(x>=len(frame)) for x in orders.values()):
                    raise ValueError("Invalid measurement order")
                geom.check(menus,test,pool,ids,orders)
                values[rep,test] = score(gram,y,menus,test,orders,tag,coverage)
                if i%25==0:
                    print(f"B76 {name} {i}/100 folds scored",flush=True)
            if not np.isfinite(values).all():
                raise ValueError("Missing decision")
            ledger = out/(name+"_losses_local.npz")
            np.savez_compressed(ledger,values=values,parents=menus.parent_id.to_numpy(dtype=str),
                                methods=np.array(METHODS),budgets=GRID,endpoints=END)
            ledgers[name] = split.sha(ledger)
            replay(name,values,ref,replays)
            checks[name] = compare(name,index,menus,values,effects,bands,costs)
            del values,gram
    for filename,rows in zip(REPORTS[:4],(effects,bands,costs,replays),strict=True):
        pd.DataFrame(rows).to_csv(out/filename,index=False)
    pd.DataFrame(coverage).to_csv(out/REPORTS[4],index=False)
    extended = {}
    for name in base.SOURCES:
        rows = [r for r in coverage if r["target"]==name and r["policy"]==design.PRIMARY
                and r["budget"]==max(GRID)]
        if len(rows)!=100:
            raise ValueError("Missing primary design for a layout")
        extended[name] = sum(r["extended_parents"]>0 for r in rows)
    matches = sum(r["match"] for r in replays)
    count = len(base.SOURCES)*(len(METHODS)-1+len(EXTRA))*(len(GRID)+1)
    ok = (len(replays)==matches==192 and len(effects)==count
          and len(bands)==count*len(review.CLUSTERS)*len(END)
          and len(coverage)==200*len(METHODS)*len(GRID)
          and sum(x["primary"] for x in bands)==6 and split.sha(path)==info["plans_sha256"]
          and len(checks)==2 and all(set(d)==set((*REQUIRED,REUSE)) for d in checks.values()))
    wins = [sum(d[c]["delta"] < -audit.TOL for d in checks.values()) for c in REQUIRED]
    result = dict(status="OK" if ok else "REVIEW",verifications=int(matches),parents=sum(base.SOURCES.values()),
        lower_greedy=int(wins[0]) if ok else None,lower_exchange=int(wins[1]) if ok else None,
        lower_matched=int(wins[2]) if ok else None,extended_folds=extended,
        internal_support=all(d[k]["support"] for d in checks.values() for k in REQUIRED) if ok else None,
        reuse_support=all(extended[s]>0 and d[REUSE]["support"] for s,d in checks.items()) if ok else None)
    split.write(out/REPORTS[-1],dict(**result,comparisons=checks,ledger_sha256=ledgers,
        plan_sha256=info["plans_sha256"],baseline_sha256=PIN,draws=audit.DRAWS,seed=review.SEED,
        sha256={k:split.sha(out/k) for k in REPORTS[:-1]},
        primary="Integrated regret of projected_panels versus binary D-opt, exchange D-opt and matched volume_panels in each study.",
        rule="Each difference below -1e-7 with protocol upper limit below zero and both equally weighted "
             "cluster differences below zero. Secondary effects and individual budgets cannot replace these six comparisons.",
        required=REQUIRED, reuse_control=REUSE,
        reuse_rule="Apply the same criterion to projected_panels versus projected_pairs in each study. "
                   "At least one fold must actually extend a menu in each study. Differences include order changes.",
        limits="Conditional reweighting of the recorded decisions. Two development studies. No external labels accessed."))
    print("B_PANEL_READOUT_{status} verified={verifications}/192 greedy={lower_greedy}/2 "
          "exchange={lower_exchange}/2 matched={lower_matched}/2 internal_support={internal_support} "
          "reuse_support={reuse_support}".format(**result),flush=True)
    return result
