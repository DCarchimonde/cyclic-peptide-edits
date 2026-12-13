"""B63. Commit the eight nested designs and verify their structural constraints."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import choice_orders as old
import coverage_challenge as split
import heldout_design as study
import source_swap
import support_design as base
import target_exchange as ex

REPORTS = ("exchange_diagnostics.csv","exchange_orders.json")
OLD_SHA = "64a7f79d60758fbc51a8a500cdc1582b8d3afb2dd648aa870452d91827f3e46f"
CONTROLS = ("d_opt_binary","d_opt_exchange","robust_choice","query_trace_binary")
METHODS = (*ex.CONFIGS,*CONTROLS)
FROZEN = "exchange_plans_local.json"


def read_orders(out,threads):
    def matched(path):
        lf = path.read_bytes().replace(b"\r\n",b"\n")
        return OLD_SHA in {hashlib.sha256(t).hexdigest() for t in (lf,lf.replace(b"\n",b"\r\n"))}
    root = base.ROOT.parent/"runs"
    for path in sorted(root.glob("choice-experiment_*/"+old.FROZEN),reverse=True):
        if path.is_file() and matched(path):
            return json.loads(path.read_bytes()),True
    print("B63 No intact B55 order file. Rebuilding the structural orders only.",flush=True)
    temp = out/"previous_local"
    temp.mkdir()
    old.main(temp,threads)
    if not matched(temp/old.FROZEN):
        raise ValueError("B55 order file differs from the frozen Windows run")
    return json.loads((temp/old.FROZEN).read_bytes()),False


def plan(gram,menus,test,pool,group,tag):
    frozen = {k:np.asarray(group["orders"][k],dtype=int) for k in CONTROLS}
    if (group["rep"]!=tag["rep"] or group["block"]!=tag["block"] or
            group["test"]!=np.flatnonzero(test).tolist()):
        raise ValueError("Wrong B55 query or split")
    bb = menus.backbone_id.to_numpy()[pool]
    left = menus.left.to_numpy()[pool]
    queries = list(menus.loc[test,["left","size","protocol_id"]].itertuples(index=False,name=None))
    bank,latent = ex.blocks(gram,left,queries)
    # Independently replay the original greedy anchor using the B28 update.
    det = []
    mask = np.ones(len(bb),bool)
    for _ in range(study.NBUY):
        j = study._choose(np.diag(latent),bb,mask)
        det.append(j)
        study._subtract(latent,j)
    det = np.asarray(det,dtype=int)
    if not np.array_equal(pool[det],frozen["d_opt_binary"]):
        raise ValueError("B55 anchor diverged")
    orders = {k:pool[ex.exchange(bank,det,bb,*params)] for k,params in ex.CONFIGS.items()}
    orders.update(frozen)
    where = {x:i for i,x in enumerate(pool)}
    diagnostics = []
    for name,order in orders.items():
        index = np.array([where[x] for x in order],dtype=int)
        diagnostics.append(dict(**tag,method=name,parents=len(queries),views=len(bank)-1,
                                **ex.diagnostic(bank,det,index)))
    return orders,diagnostics


def main(out:Path,threads:int):
    if (study.NBUY!=8 or base.RIDGE!=ex.RIDGE or len(METHODS)!=8 or
            study.REPS!=tuple(range(1,21)) or list(base.SOURCES.values())!=[636,458]):
        raise ValueError("Changed benchmark")
    schedules,reused = read_orders(out,threads)
    tables,_ = base.frozen_inputs()
    plans,diagnostics = {},[]
    with threadpool_limits(limits=threads):
        for idx,(name,count) in enumerate(base.SOURCES.items()):
            f = tables.loc[tables.source.eq(name)].reset_index(drop=True)
            menus = base.groups(f,count)
            ids = study.identities(f,menus)
            if schedules[name]["pair_ids"]!=f.pair_id.tolist() or source_swap.STRUCTURE!=[
                    "pair_id","parent_smiles","variant_smiles","parent_n_idx"]:
                raise ValueError("Unexpected feature roster or row order")
            gram = base.design_matrix(f[source_swap.STRUCTURE])
            folds = study.layouts(idx,name,menus,ids,[])
            frozen = []
            for i,((tag,test,pool),row) in enumerate(zip(folds,schedules[name]["folds"],strict=True),1):
                orders,diag = plan(gram,menus,test,pool,row,tag)
                bills = study._checked_orders(menus,test,pool,orders,ids,tag)
                if len(bills)!=64 or tuple(orders)!=METHODS:
                    raise ValueError("Budget or design labels changed")
                diagnostics.extend(diag)
                frozen.append(dict(rep=row["rep"],block=row["block"],test=row["test"],orders=old.manifest(orders)))
                if i%10==0:
                    print(f"B63 {name} {i}/100 folds frozen",flush=True)
            if len(frozen)!=100:
                raise ValueError("Incomplete layouts")
            plans[name] = dict(pair_ids=f.pair_id.tolist(),folds=frozen)
            del gram
    split.write(out/FROZEN,plans)
    pd.DataFrame(diagnostics).to_csv(out/REPORTS[0],index=False)
    primary = [r for r in diagnostics if r["method"]==ex.PRIMARY]
    result = dict(status="OK",folds=len(primary),controls_reused=reused,arms=len(METHODS),
                  changed=sum(r["changed_positions"]>0 for r in primary),
                  min_retained=min(r["prefix_floor"] for r in primary),
                  min_omission_gain=min(r["worst_gain"] for r in primary))
    split.write(out/REPORTS[1],dict(**result,anchor=OLD_SHA,plans_sha256=split.sha(out/FROZEN),
        diagnostic_sha256=split.sha(out/REPORTS[0]),methods=list(METHODS),
        core_inputs=base.ARCHIVE,scope="Mean information over eight nested prefixes. Structural check only."))
    print("B_EXCHANGE_ORDERS_OK folds={folds} changed={changed} min_retained={min_retained:.6f}".format(**result),
          flush=True)
    return result
