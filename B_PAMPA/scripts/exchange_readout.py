"""B64. A paired locked comparison and decomposition of gains and harms."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import decision_compare as review
import exchange_orders as design
import heldout_design as study
import source_swap
import support_design as base
import target_exchange as ex

REPORTS = ("exchange_effects.csv","exchange_intervals.csv","exchange_costs.csv",
           "exchange_replay.csv","exchange_status.json")
PIN = "ee2047470679ebaaf7187c6c0a09808e115c06229b17901e546df998f221101f"
REQUIRED = ("d_opt_binary","d_opt_exchange")
METHODS = design.METHODS
GRID = review.GRID
END = review.ENDPOINTS


def load_reference():
    p = base.ROOT/"choice_review/decision_effects.csv"
    lf = p.read_bytes().replace(b"\r\n",b"\n")
    if PIN not in {hashlib.sha256(b).hexdigest() for b in (lf,lf.replace(b"\n",b"\r\n"))}:
        raise ValueError("Restore B57 decision_effects.csv")
    frame = pd.read_csv(p,float_precision="round_trip")
    return frame[frame.budget.notna() & frame.policy.eq("robust_choice")].set_index(
        ["target","control","budget"],verify_integrity=True)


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
        first = method=="robust_choice"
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
    comparisons = [(ex.PRIMARY,m) for m in METHODS if m!=ex.PRIMARY]
    comparisons += [("robust_choice","d_opt_binary")]
    for method,control in comparisons:
        required = method==ex.PRIMARY and control in REQUIRED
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
        if required:
            p,bk = results["protocol_id"],results["backbone_id"]
            checks[control] = dict(delta=p["delta"],upper=p["upper"],protocol_equal=p["equal"],
                 backbone_equal=bk["equal"],support=bool(p["delta"] < -audit.TOL and p["upper"]<0
                                                       and max(p["equal"],bk["equal"])<0))
    return checks


def main(out:Path,threads:int):
    info = json.loads((out/design.REPORTS[1]).read_bytes())
    path = out/design.FROZEN
    if (info["status"]!="OK" or split.sha(path)!=info["plans_sha256"] or info["core_inputs"]!=base.ARCHIVE
            or info["methods"]!=list(METHODS) or tuple(END)!=("regret","hit","large_loss")
            or audit.DRAWS!=5000 or list(GRID)!=list(range(2,17,2))):
        raise ValueError("Design or comparison protocol changed")
    plan = json.loads(path.read_bytes())
    tables,_ = base.frozen_inputs()
    ref = load_reference()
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
            if plan[name]["pair_ids"]!=frame.pair_id.tolist():
                raise ValueError("Row order mismatch")
            folds = study.layouts(index,name,menus,ids,[])
            for i,((tag,test,pool),frozen) in enumerate(zip(folds,plan[name]["folds"],strict=True),1):
                rep = tag["rep"]-1
                if (frozen["test"]!=np.flatnonzero(test).tolist() or frozen["rep"]!=rep+1
                        or frozen["block"]!=tag["block"] or tuple(frozen["orders"])!=METHODS
                        or not np.isnan(values[rep,test]).all()):
                    raise ValueError("Frozen membership or order changed")
                orders = {k:np.asarray(v,dtype=int) for k,v in frozen["orders"].items()}
                study._checked_orders(menus,test,pool,orders,ids,tag)
                values[rep,test] = score(gram,y,menus,test,orders)
                if i%25==0:
                    print(f"B64 {name} {i}/100 folds scored",flush=True)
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
    matches = sum(r["match"] for r in replays)
    ok = (len(replays)==matches==192 and len(effects)==144 and len(bands)==864
          and sum(x["primary"] for x in bands)==4 and split.sha(path)==info["plans_sha256"])
    wins = [sum(d[c]["delta"] < -audit.TOL for d in checks.values()) for c in REQUIRED]
    result = dict(status="OK" if ok else "REVIEW",verifications=int(matches),parents=sum(base.SOURCES.values()),
        lower_greedy=int(wins[0]) if ok else None,lower_exchange=int(wins[1]) if ok else None,
        internal_support=all(v["support"] for d in checks.values() for v in d.values()) if ok else None)
    split.write(out/REPORTS[-1],dict(**result,comparisons=checks,ledger_sha256=ledgers,
        plan_sha256=info["plans_sha256"],baseline_sha256=PIN,draws=audit.DRAWS,seed=review.SEED,
        sha256={k:split.sha(out/k) for k in REPORTS[:4]},
        primary="Protocol exchange must improve integrated regret over both frozen D-opt alternatives in both studies.",
        limits="Conditional reweighting only. Two development studies. All external measurements sealed."))
    print("B_EXCHANGE_READOUT_{status} verified={verifications}/192 greedy={lower_greedy}/2 "
          "exchange={lower_exchange}/2 internal_support={internal_support}".format(**result),flush=True)
    return result
