"""B56. Score fixed purchase lists under one common ridge decoder."""
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import choice_orders as plan
import cluster_review as audit
import coverage_challenge as split
import decision_compare as compare
import heldout_design as study
import source_swap
import support_design as base

REPORTS = ("choice_replay.csv","choice_readout.json")
PIN = "3748f8ee9597cec56ceb84966c4c4ae30f2fa0388bdd154442ada362b68abf08"
BASELINES = ("d_opt_binary","query_trace_binary","query_nearest_binary","random_binary")
POLICIES = plan.FIXED+("random_binary",)
GRID = compare.GRID


def reference():
    path = base.ROOT/"transfer_review/curve_values.csv"
    lf = path.read_bytes().replace(b"\r\n",b"\n")
    if PIN not in {hashlib.sha256(b).hexdigest() for b in (lf,lf.replace(b"\n",b"\r\n"))}:
        raise ValueError("Restore B51 curve_values.csv")
    return pd.read_csv(path,float_precision="round_trip").set_index(["target","policy","budget"],verify_integrity=True)


def readout(gram,menus,test,orders,y):
    sizes = menus["size"].to_numpy()
    q = np.flatnonzero(np.repeat(test,sizes))
    left = menus.left.to_numpy()
    query = menus.loc[test].copy().reset_index(drop=True)
    query["left"] = np.cumsum(sizes[test])-sizes[test]
    zero = np.zeros((len(y),1))
    scores = []
    # No query outcomes enter this loop. Include ties when scoring each stream.
    for name in plan.ARMS:
        for cost in GRID:
            a = left[orders[name][:cost//2]]
            labels = y[a]-y[a+1]
            scores.append(base.adjust(gram,zero,q,a,a+1,labels)[:,0])
    loss,hit = base.outcomes(y[q],np.column_stack(scores),query)
    cube = np.stack((loss,hit,loss>=audit.LARGE),axis=-1).reshape(len(query),len(plan.ARMS),len(GRID),3)
    k = len(plan.FIXED)
    return np.concatenate((cube[:,:k],cube[:,k:].mean(axis=1,keepdims=True)),axis=1)


def main(out:Path,threads:int):
    reference_data = reference()
    path = out/plan.FROZEN
    info = json.loads((out/plan.REPORTS[1]).read_text(encoding="utf-8"))
    if (info["status"]!="OK" or split.sha(path)!=info["order_sha256"]
            or set(POLICIES)!=set(compare.POLICIES) or info["source_blobs"]!=base.ARCHIVE):
        raise ValueError("Purchase manifest is missing or changed")
    schedules = json.loads(path.read_text(encoding="utf-8"))
    data,_ = base.frozen_inputs()
    ledger = out/compare.LEDGER
    replay,rows = [],0
    width = len(POLICIES)*len(GRID)
    with threadpool_limits(limits=threads), gzip.open(ledger,"wt",compresslevel=3,encoding="utf-8",newline="") as file:
        for idx,(source,n) in enumerate(base.SOURCES.items()):
            frame = data.loc[data.source.eq(source)].reset_index(drop=True)
            menus = base.groups(frame,n)
            ids = study.identities(frame,menus)
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            y = frame.variant_y.to_numpy(float)
            frozen = schedules[source]
            if frame.pair_id.tolist()!=frozen["pair_ids"]:
                raise ValueError("Changed row ordering")
            counts = np.zeros((20,n),dtype=int)
            totals = np.zeros((len(POLICIES),len(GRID),3))
            folds = study.layouts(idx,source,menus,ids,[])
            for i,((tag,test,pool),given) in enumerate(zip(folds,frozen["folds"],strict=True),1):
                if (given["rep"]!=tag["rep"] or given["block"]!=tag["block"] or
                        given["test"]!=np.flatnonzero(test).tolist() or tuple(given["orders"])!=plan.ARMS):
                    raise ValueError("Mismatched fold, policies or query rows")
                orders = {k:np.array(s,dtype=int) for k,s in given["orders"].items()}
                study._checked_orders(menus,test,pool,orders,ids,tag)
                values = readout(gram,menus,test,orders,y)
                counts[tag["rep"]-1,test] += 1
                totals += values.sum(axis=0)
                table = menus.loc[test,study.KEYS].reset_index(drop=True)
                table = table.iloc[np.repeat(np.arange(len(table)),width)].reset_index(drop=True)
                table["target"],table["rep"],table["block"] = source,tag["rep"],tag["block"]
                table["policy"] = np.tile(np.repeat(POLICIES,len(GRID)),len(values))
                table["budget"] = np.tile(GRID,len(values)*len(POLICIES))
                table[list(compare.ENDPOINTS)] = values.reshape(-1,3)
                table.to_csv(file,index=False,header=rows==0)
                rows += len(table)
                if i%25==0:
                    print(f"B56 {source} {i}/100 decision readouts",flush=True)
            if not (counts==1).all():
                raise ValueError("Each layout must cover every parent exactly once")
            means = totals/counts.sum()
            for name in BASELINES:
                for j,cost in enumerate(GRID):
                    a = reference_data.loc[(source,name,cost)]
                    if a.parents!=n or a.layouts!=20:
                        raise ValueError("Incorrect historical denominator")
                    for k,end in enumerate(compare.ENDPOINTS):
                        value = float(means[POLICIES.index(name),j,k])
                        expected = float(a[end])
                        replay.append(dict(target=source,policy=name,budget=cost,metric=end,
                            observed=value,expected=expected,match=bool(abs(value-expected)<=audit.TOL)))
            del gram
    pd.DataFrame(replay).to_csv(out/REPORTS[0],index=False)
    matches = sum(int(r["match"]) for r in replay)
    ok = (len(replay)==matches==192 and split.sha(path)==info["order_sha256"] and
          rows==sum(base.SOURCES.values())*20*width)
    result = dict(status="OK" if ok else "REVIEW",replay=matches,checks=len(replay),rows=rows)
    split.write(out/REPORTS[1],dict(**result,order_sha256=info["order_sha256"],
                ledger_sha256=split.sha(ledger),reference_sha256=PIN))
    print("B_CHOICE_READOUT_{status} replay={replay}/{checks} rows={rows}".format(**result),flush=True)
    return result
