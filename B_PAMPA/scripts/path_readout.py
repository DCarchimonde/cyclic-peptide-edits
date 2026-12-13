"""B95. Score the frozen B94 orders and replay four B89 policies.

The primary comparison uses all eight prefixes against each original D-opt
control in both studies. The remaining comparisons are diagnostic.
"""
import hashlib
from io import BytesIO
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import decision_compare as review
import path_orders as design
import heldout_design as study
import source_swap
import support_design as base

REPORTS = ("path_effects.csv","path_intervals.csv","path_costs.csv",
           "path_replay.csv","path_folds.csv","path_status.json")
# The Windows return file uses CRLF. A GitHub download may use LF.
PIN = "daab6756859d703f3a2876a150a71d76ce44f753dae98043163a43f795d64db6"
PIN_LF = "c580840f5efe4764b6540dffdbd0e538bb8e7b0f360b7e34ede07e203df0cc7d"
REQUIRED = ("d_opt_binary","d_opt_exchange")
STRONGER = ("d_opt_dp","locked_volume")
TRANSFER = ("geometry_path",)
REPLAY = ("transport_dp","d_opt_dp",*REQUIRED)
METHODS = tuple(design.METHODS)
PAIRS = tuple((design.PRIMARY,m) for m in METHODS[1:])+(("locked_transfer","transport_dp"),)
GRID = review.GRID
END = review.ENDPOINTS


def load_reference():
    p = base.ROOT/"transport_review/transport_effects.csv"
    data = p.read_bytes()
    if hashlib.sha256(data).hexdigest() not in (PIN,PIN_LF):
        raise ValueError("Restore B89 results/transport_review/transport_effects.csv")
    frame = pd.read_csv(BytesIO(data),float_precision="round_trip")
    ref = frame[frame.budget.notna() & frame.policy.eq("transport_dp")].set_index(
        ["target","control","budget"],verify_integrity=True)
    if len(frame)!=180 or len(ref)!=144 or set(ref.index.get_level_values("target"))!=set(base.SOURCES):
        raise ValueError("Incomplete B89 reference")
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
    for method in REPLAY:
        first = method=="transport_dp"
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
    for method,control in PAIRS:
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
        # Split aggregate regret change into savings and harm, preserving the
        # repeated-layout pairing. Full-budget rows are descriptive only.
        for label,idx in (("all",np.ones(len(menus),bool)),("binary",menus["size"].eq(2).to_numpy()),
                          ("three_plus",menus["size"].gt(2).to_numpy())):
            if not idx.any():
                continue
            sub = raw[:,idx,:,:]
            for col,block in ((-1,sub),(-2,sub[:,:,-1:,:])):
                diff = block[:,:,:,0]
                gain = np.maximum(-diff,0)
                harm = np.maximum(diff,0)
                pos = diff>audit.TOL
                neg = diff < -audit.TOL
                if abs(harm.mean()-gain.mean()-d[idx,col,0].mean())>1.e-10:
                    raise ArithmeticError("Cost decomposition failed")
                costs.append(dict(target=name,policy=method,control=control,menu=label,parents=int(idx.sum()),
                    integrated=col==-1,budget=None if col==-1 else GRID[-1],
                    decisions=diff.size,improved_fraction=neg.mean(),worsened_fraction=pos.mean(),
                    mean_improvement=gain[neg].mean() if neg.any() else None,
                    mean_deterioration=harm[pos].mean() if pos.any() else None,
                    saved_per_decision=gain.mean(),lost_per_decision=harm.mean(),
                    net_regret_change=diff.mean(),delta_hit=block[:,:,:,1].mean(),
                    delta_large_loss=block[:,:,:,2].mean()))
        results = {k:review.intervals(tags,d,w,k,bands) for k,w in grouping.items()}
        if method==design.PRIMARY:
            p,bk = results["protocol_id"],results["backbone_id"]
            checks[control] = dict(delta=p["delta"],upper=p["upper"],protocol_equal=p["equal"],
                 gain_at_16=float(-d[:,-2,0].mean()),delta_hit_at_16=float(d[:,-2,1].mean()),
                 backbone_equal=bk["equal"],support=bool(p["delta"] < -audit.TOL and p["upper"]<0
                                                       and max(p["equal"],bk["equal"])<0))
    return checks


def main(out:Path,threads:int):
    info = json.loads((out/design.REPORTS[1]).read_bytes())
    path = out/design.FROZEN
    if (threads<1 or design.PRIMARY!="balanced_path"
            or METHODS!=(design.PRIMARY,"free_path","locked_transfer","locked_volume",
                         "rank_sum","geometry_path",*REPLAY)
            or base.SOURCES!=review.COUNTS or tuple(study.REPS)!=review.REPS or study.NBUY!=8
            or base.RIDGE!=0.25 or audit.TOL!=1.e-7 or tuple(review.CLUSTERS)!=("protocol_id","backbone_id")
            or info["status"]!="OK" or split.sha(path)!=info["plans_sha256"] or info["core_inputs"]!=base.ARCHIVE
            or info["methods"]!=list(METHODS) or tuple(END)!=("regret","hit","large_loss")
            or audit.DRAWS!=5000 or list(GRID)!=list(range(2,17,2))):
        raise ValueError("Design or comparison protocol changed")
    plan = json.loads(path.read_bytes())
    if set(plan)!=set(base.SOURCES):
        raise ValueError("Missing or unexpected study in the frozen schedule")
    selection = out/design.REPORTS[0]
    if info["selection_sha256"]!=split.sha(selection):
        raise ValueError("Order metadata changed after lock")
    records = pd.read_csv(selection).set_index(["target","rep","block"],verify_integrity=True)
    if len(records)!=200 or "queries" not in records:
        raise ValueError("Missing frozen B94 metadata")
    tables,_ = base.frozen_inputs()
    ref = load_reference()
    details = []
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
                if records.loc[(name,tag["rep"],tag["block"]),"queries"]!=int(test.sum()):
                    raise ValueError("Changed query denominator")
                fold_values = score(gram,y,menus,test,orders)
                values[rep,test] = fold_values
                for method,control in PAIRS:
                    x,z = orders[method],orders[control]
                    common = int(np.logical_and.accumulate(x==z).sum())
                    overlap = len(set(x).intersection(z))
                    delta = fold_values[:,METHODS.index(method)]-fold_values[:,METHODS.index(control)]
                    if common and np.max(np.abs(delta[:,:common]))>1.e-10:
                        raise ValueError("Identical prefixes produced different outcomes")
                    details.append(dict(**tag,queries=int(test.sum()),policy=method,control=control,
                        purchases_per_policy=2*study.NBUY,common_prefix_pairs=common,common_pairs=overlap,
                        same_order=common==study.NBUY,same_set=overlap==study.NBUY,
                        integrated_gain=-delta[:,:,0].mean(),gain_at_16=-delta[:,-1,0].mean(),
                        delta_hit=delta[:,:,1].mean(),delta_hit_at_16=delta[:,-1,1].mean(),
                        delta_large_loss=delta[:,:,2].mean(),delta_large_loss_at_16=delta[:,-1,2].mean()))
                if i%25==0:
                    print(f"B95 {name} {i}/100 folds scored",flush=True)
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
    detailed = pd.DataFrame(details)
    effects_index = {(r["target"],r["policy"],r["control"],r["budget"]):r for r in effects}
    for (name,method,control),rows in detailed.groupby(["target","policy","control"]):
        if (len(rows)!=100 or rows.duplicated(["rep","block"]).any() or
                not rows.groupby("rep").queries.sum().eq(base.SOURCES[name]).all()):
            raise ValueError("Incomplete paired fold ledger")
        for cost,key in ((None,"integrated_gain"),(GRID[-1],"gain_at_16")):
            gain = np.average(rows[key],weights=rows.queries)
            diff = effects_index[name,method,control,cost]["delta_regret"]
            if abs(gain+diff)>1.e-9:
                raise ValueError("Fold and parent denominators differ")
    detailed.to_csv(out/REPORTS[4],index=False)
    matches = sum(r["match"] for r in replays)
    ok = (len(replays)==matches==192 and len(effects_index)==len(effects)==180 and len(bands)==1080
          and len(details)==2000 and sum(x["primary"] for x in bands)==4
          and split.sha(path)==info["plans_sha256"] and split.sha(selection)==info["selection_sha256"]
          and len(checks)==2 and all(set(d)==set(METHODS[1:]) for d in checks.values()))

    def wins(control):
        return int(sum(d[control]["delta"] < -audit.TOL for d in checks.values())) if ok else None

    def passed(group):
        return all(d[k]["support"] for d in checks.values() for k in group) if ok else None

    count = sum(d[k]["support"] for d in checks.values() for k in REQUIRED) if ok else None
    result = dict(status="OK" if ok else "REVIEW",verifications=int(matches),parents=sum(base.SOURCES.values()),
        lower_greedy=wins("d_opt_binary"),lower_exchange=wins("d_opt_exchange"),
        lower_dp=wins("d_opt_dp"),lower_volume=wins("locked_volume"),
        supported_primary=count,internal_support=passed(REQUIRED),
        stronger_support=passed(STRONGER),transfer_support=passed(TRANSFER))
    split.write(out/REPORTS[-1],dict(**result,comparisons=checks,ledger_sha256=ledgers,
        plan_sha256=info["plans_sha256"],selection_sha256=info["selection_sha256"],
        baseline_sha256=PIN,baseline_sha256_lf=PIN_LF,draws=audit.DRAWS,seed=review.SEED,
        sha256={k:split.sha(out/k) for k in REPORTS[:-1]},
        primary="Integrated regret of balanced_path minus each original D-opt control in each study.",
        rule="Each difference below -1e-7 with protocol upper limit below zero and both equal-cluster "
             "differences below zero. All four primary comparisons must pass.",
        required=REQUIRED,stronger=STRONGER,transfer=TRANSFER,
        diagnostics="A positive gain is control regret minus policy regret. All delta columns are policy "
                    "minus control. Orders have eight disjoint pairs, two distinct variants per pair. "
                    "A fold contributes in proportion to query count. Report all eight prefixes equally.",
        limits="Conditional reweighting at fixed orders in two development studies. Secondary comparisons, "
               "menu sizes, hit rate and individual budgets cannot replace the primary comparison. "
               "The shared pool may already depend on donor scores. Geometry and locked volume isolate scoring within that pool. No external labels scored."))
    print("B_PATH_READOUT_{status} verified={verifications}/192 greedy={lower_greedy}/2 "
          "exchange={lower_exchange}/2 passed={supported_primary}/4 "
          "internal_support={internal_support} stronger_support={stronger_support} "
          "transfer_support={transfer_support}".format(**result),flush=True)
    return result
