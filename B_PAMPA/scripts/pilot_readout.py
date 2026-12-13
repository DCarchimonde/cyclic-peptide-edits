"""B81. Evaluate locked two-stage policies. Replay the four B71 controls."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import decision_compare as review
import pilot_orders as design
import heldout_design as study
import source_swap
import support_design as base

REPORTS = ("pilot_effects.csv","pilot_intervals.csv","pilot_costs.csv",
           "pilot_replay.csv","pilot_feedback.csv","pilot_status.json")
PIN = "83cf13618f14c08f51631a70d13c4d0551cfbb1e553efd589a961f94b76d7c0b"
REQUIRED = ("d_opt_binary","d_opt_exchange")
FALSIFIERS = ("blind_swap","flip_second")
REPLAY = ("learned_swap",*REQUIRED,"query_trace_binary")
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


def score(gram,y,menus,test,orders):
    sizes = menus["size"].to_numpy()
    q = np.flatnonzero(np.repeat(test,sizes))
    view = menus.loc[test].reset_index(drop=True).copy()
    view["left"] = np.cumsum(sizes[test])-sizes[test]
    left = menus.left.to_numpy()
    zero = np.zeros((len(y),1))
    batch = []
    for method in METHODS:
        for cost in GRID:
            a = left[orders[method][:cost//2]]
            batch.append(base.adjust(gram,zero,q,a,a+1,y[a]-y[a+1]))
    loss,hit = base.outcomes(y[q],np.concatenate(batch,axis=1),view)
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
    comparisons += [("learned_swap","d_opt_binary")]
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
        if control in REQUIRED:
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
        if method==design.PRIMARY and control in (*REQUIRED,*FALSIFIERS):
            p,bk = results["protocol_id"],results["backbone_id"]
            checks[control] = dict(delta=p["delta"],upper=p["upper"],protocol_equal=p["equal"],
                 backbone_equal=bk["equal"],support=bool(p["delta"] < -audit.TOL and p["upper"]<0
                                                       and max(p["equal"],bk["equal"])<0))
    return checks


def main(out:Path,threads:int):
    info = json.loads((out/design.REPORTS[1]).read_bytes())
    path = out/design.FROZEN
    if (design.PRIMARY!="conditional_swap" or tuple(design.CONTROLS)!=REPLAY
            or tuple(METHODS)!=(design.PRIMARY,*FALSIFIERS,"exchange_pilot","one_step",*REPLAY)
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
    selection = out/design.REPORTS[0]
    if info["selection_sha256"]!=split.sha(selection):
        raise ValueError("Purchase estimates changed after lock")
    predicted = pd.read_csv(selection).set_index(["target","rep","block"],verify_integrity=True)
    if len(predicted)!=200:
        raise ValueError("Missing frozen pilot information")
    calibration = []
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
                if any(x.shape!=(study.NBUY,) or x.dtype.kind not in "ui" or
                       np.any(x<0) or np.any(x>=n) for x in orders.values()):
                    raise ValueError("Invalid measurement order")
                bills = study._checked_orders(menus,test,pool,orders,ids,tag)
                if len(bills)!=len(METHODS)*study.NBUY:
                    raise ValueError("Incorrect measurement budget")
                values[rep,test] = score(gram,y,menus,test,orders)
                estimate = predicted.loc[(name,tag["rep"],tag["block"])]
                if estimate["queries"]!=int(test.sum()):
                    raise ValueError("Incorrect pilot denominator")
                def at(m):
                    return values[rep,test,METHODS.index(m),:,0]
                for m in (design.PRIMARY,*FALSIFIERS,"one_step","exchange_pilot"):
                    root = "d_opt_exchange" if m=="exchange_pilot" else "d_opt_binary"
                    if (not np.array_equal(orders[m][:2],orders[root][:2]) or
                         not np.allclose(at(m)[:,:2],at(root)[:,:2],atol=1.e-10,rtol=0)):
                        raise ValueError("A policy used different pilot purchases or losses")
                gain = at("d_opt_binary")-at(design.PRIMARY)
                feedback = at("blind_swap")-at(design.PRIMARY)
                changed = not np.array_equal(orders["blind_swap"],orders[design.PRIMARY])
                if changed!=bool(estimate["changed_from_blind"]) or (not changed and np.max(abs(feedback))>1.e-10):
                    raise ValueError("Inconsistent feedback ablation")
                calibration.append(dict(**tag,queries=int(test.sum()),changed_from_blind=changed,
                    realized_net=gain.mean(),post_pilot_net=gain[:,2:].mean(),
                    feedback_net=feedback.mean(),post_pilot_feedback=feedback[:,2:].mean(),
                    gross_savings=np.maximum(feedback,0.).mean(),gross_harm=np.maximum(-feedback,0.).mean()))
                if i%25==0:
                    print(f"B81 {name} {i}/100 folds scored",flush=True)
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
    detailed = pd.DataFrame(calibration)
    for name in base.SOURCES:
        rows = detailed.loc[detailed.target.eq(name)]
        observed = np.average(rows.realized_net, weights=rows.queries)
        if len(rows)!=100 or abs(observed+checks[name]["d_opt_binary"]["delta"])>1e-9:
            raise ValueError("Greedy comparison has a different denominator")
        if abs(np.average(rows.feedback_net,weights=rows.queries)+checks[name]["blind_swap"]["delta"])>1.e-9:
            raise ValueError("Feedback comparison has a different denominator")
    detailed.to_csv(out/REPORTS[4],index=False)
    matches = sum(r["match"] for r in replays)
    ok = (len(replays)==matches==192 and len(effects)==162 and len(bands)==972
          and sum(x["primary"] for x in bands)==4 and split.sha(path)==info["plans_sha256"]
          and len(checks)==2 and all(set(d)==set(REQUIRED+FALSIFIERS) for d in checks.values()))
    wins = [sum(d[c]["delta"] < -audit.TOL for d in checks.values()) for c in REQUIRED]
    result = dict(status="OK" if ok else "REVIEW",verifications=int(matches),parents=sum(base.SOURCES.values()),
        lower_greedy=int(wins[0]) if ok else None,lower_exchange=int(wins[1]) if ok else None,
        internal_support=all(d[k]["support"] for d in checks.values() for k in REQUIRED) if ok else None,
        feedback_support=all(d[k]["support"] for d in checks.values() for k in FALSIFIERS) if ok else None)
    split.write(out/REPORTS[-1],dict(**result,comparisons=checks,ledger_sha256=ledgers,
        plan_sha256=info["plans_sha256"],baseline_sha256=PIN,draws=audit.DRAWS,seed=review.SEED,
        sha256={k:split.sha(out/k) for k in REPORTS[:-1]},
        primary="Integrated regret of conditional_swap minus both D-opt alternatives on both development studies.",
        rule="Each difference below -1e-7 with protocol upper limit below zero and both equally weighted "
             "cluster differences below zero. No substitution of secondary or individual budget contrasts.",
        required=REQUIRED, falsifiers=FALSIFIERS,
        falsification="All four ablation contrasts must independently pass the same numerical rule. This "
                      "separate check cannot establish a mechanism or rescue the primary gate.",
        limits="Conditional reweighting over fixed decisions. Two pilot pairs are used for choosing "
               "the completion. Two development studies. No external labels accessed."))
    print("B_PILOT_READOUT_{status} verified={verifications}/192 greedy={lower_greedy}/2 "
          "exchange={lower_exchange}/2 internal_support={internal_support} "
          "feedback_support={feedback_support}".format(**result),flush=True)
    return result
