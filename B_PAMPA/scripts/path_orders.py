"""B94. Freeze nested reference purchases before scoring any new policy."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import coverage_challenge as split
import heldout_design as study
import policy_features as feat
import query_design as query
import source_swap
import support_design as base
import path_search as search
import transport_moments as fit

PRIMARY = "balanced_path"
CONTROLS = ("transport_dp","d_opt_dp","d_opt_binary","d_opt_exchange")
METHODS = (*search.NAMES,*CONTROLS)
REPORTS = ("path_designs.csv","path_orders.json")
FROZEN = "path_plans_local.json"
PIN = "009ce927d023c23f6d1fe89d76ad7351b4de515b4ac09a60856f594282dbe62f"
MODEL = "09a898b728f5fa8b53b6095e83586f1d06b6f094d92e3e0c4c2329755f5fac48"


# A fresh Linux rebuild also reproduced the archived B89 table byte-for-byte
# after normalizing line endings. Retain the original Windows pin separately.
LINUX_PIN = "6fade4b615fe112ffc9971535f54e5477a1bac8a625c1ebce4667b5fb98e8839"
LINUX_MODEL = "cbaee90feec088858cbea2c8a98e55bf1c70bf5792fc9f086889270b26ba5d61"


def prior():
    for p in sorted((base.ROOT.parent/"runs").glob("transport-experiment_*/transport_plans_local.json"),reverse=True):
        folder = p.parent
        header = folder/fit.REPORTS[1]
        if not header.is_file() or (split.sha(p),split.sha(header)) not in (
                (PIN,MODEL),(LINUX_PIN,LINUX_MODEL)):
            continue
        meta = json.loads(header.read_bytes())
        if all((folder/f).is_file() for f in [fit.REPORTS[0],*(fit.path(folder,n) for n in base.SOURCES)]):
            return folder, json.loads(p.read_bytes()), meta
    raise FileNotFoundError("Restore the original RP86 B_PAMPA/runs/transport-experiment_* folder with both local npz files and plans")


def estimate(gram,menus,index,test,pool,bank,anchor,replay):
    """No observed target values, pilot-selected controls or assay IDs supplied."""
    owner,u,v,ref,left = index
    take = np.flatnonzero(test[owner])
    pos = np.searchsorted(ref,pool)
    if not np.array_equal(ref[pos],pool):
        raise ValueError("Changed reference pool")
    sizes = menus["size"].to_numpy()[owner[take]]
    # Binary and triple exact for the centered Gaussian working model.
    # In larger menus average over all uniformly drawn triples.
    w = np.where(sizes==2,1.,3./(sizes*(sizes-1)))/test.sum()
    y = left[pos]
    r = query.contrast_kernel(gram,y,y+1,y,y+1)+base.RIDGE*np.eye(len(y))
    c = query.contrast_kernel(gram,u[take],v[take],y,y+1)
    bb = menus.backbone_id.to_numpy()[pool]
    roots = np.searchsorted(pool,anchor)
    if not np.array_equal(pool[roots],anchor) or (np.diff(pool)<=0).any():
        raise ValueError("Unsorted or incompatible purchase anchors")
    real = bank[0][np.ix_(take,pos)]
    b = real*np.sqrt(np.diag(r))
    mapped = np.searchsorted(pool,replay)
    if not np.array_equal(pool[mapped],replay):
        raise ValueError("Invalid replay coordinates")
    paths,stats = search.design(r,c,b,w,bb,roots,mapped)
    return {m:pool[v] for m,v in paths.items()},stats


def main(out:Path,threads:int):
    folder,plans0,meta = prior()
    if (meta["status"]!="OK" or meta["core_inputs"]!=base.ARCHIVE or meta["directions"]!=2
        or meta["models"]!=fit.PARAM or study.NBUY!=search.K or base.RIDGE!=search.RIDGE
        or split.sha(folder/fit.REPORTS[0])!=meta["report_sha256"] or set(plans0)!=set(base.SOURCES)):
        raise ValueError("Changed moment fit or inputs")
    rows,plans = [],{}
    with threadpool_limits(limits=min(threads,2)):
        for idx,(name,(frame,menus,ids)) in enumerate(feat.load_inputs().items()):
            p = fit.path(folder,name)
            saved = plans0[name]
            if meta["hashes"][name]!=split.sha(p) or saved["pair_ids"]!=frame.pair_id.tolist():
                raise ValueError("Incorrect study, bank or row order")
            with np.load(p,allow_pickle=False) as data:
                donor = str(data["donor"].item())
                if ({name,donor}!=set(base.SOURCES) or name!=str(data["target"].item()) or
                    not np.array_equal(data["pair_ids"],frame.pair_id.to_numpy(dtype=str))):
                    raise ValueError("Check cross-study direction")
                bank = data["real"],data["null"]
            index = fit.indexing(menus,ids)
            if any(a.shape!=(len(index[0]),len(index[3])) for a in bank):
                raise ValueError("Incorrect moment shape")
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            folds = []
            layouts = study.layouts(idx,name,menus,ids,[])
            for j,((tag,test,pool),old) in enumerate(zip(layouts,saved["folds"],strict=True),1):
                if (tag["rep"]!=old["rep"] or tag["block"]!=old["block"] or old["test"]!=np.flatnonzero(test).tolist()):
                    raise ValueError("Prior fold assignments changed")
                anchors = {k:np.array(old["orders"][k],dtype=int) for k in CONTROLS[2:]}
                study._checked_orders(menus,test,pool,anchors,ids,tag)
                orders,stats = estimate(gram,menus,index,test,pool,bank,np.stack(list(anchors.values())),
                                        np.array([old["orders"][m] for m in CONTROLS[:2]],dtype=int))
                orders.update({m:np.array(old["orders"][m],dtype=int) for m in CONTROLS})
                bills = study._checked_orders(menus,test,pool,orders,ids,tag)
                if len(bills)!=80 or tuple(orders)!=METHODS:
                    raise ValueError("Unmatched policies or cost")
                folds.append(dict(rep=tag["rep"],block=tag["block"],test=old["test"],
                                  orders={m:jx.tolist() for m,jx in orders.items()}))
                rows.append(dict(**tag,donor=donor,queries=int(test.sum()),pool=len(pool),**stats))
                if j%10==0:
                    print(f"B94 {name} {j}/100 schedules locked",flush=True)
            plans[name] = dict(pair_ids=saved["pair_ids"],folds=folds)
    if len(rows)!=200 or any(row["target"]==row["donor"] for row in rows):
        raise ValueError("Incomplete or self-fitted scheduling")
    split.write(out/FROZEN,plans)
    pd.DataFrame(rows).to_csv(out/REPORTS[0],index=False)
    result = dict(status="OK",folds=len(rows),states=sum(r["states"] for r in rows),
                  changed_vs_mean=sum(r["differs_mean"] for r in rows),
                  changed_vs_det=sum(r["differs_det"] for r in rows),max_check=max(r["max_check"] for r in rows))
    split.write(out/REPORTS[1],dict(**result,plans_sha256=split.sha(out/FROZEN),methods=METHODS,
        core_inputs=base.ARCHIVE,selection_sha256=split.sha(out/REPORTS[0]),prior_sha256=split.sha(folder/"transport_plans_local.json"),
        model_sha256=split.sha(folder/fit.REPORTS[1]),width=search.WIDTH,
        note="States count distinct feasible sets summed over folds, shared across policies. "
             "Fixed schedules use ranks conditional on the greedy opening pair. "
             "The original B88 search is checked on both archived raw objectives."))
    print("B_PATH_ORDERS_OK folds={folds} states={states} changed_vs_det={changed_vs_det} "
          "changed_vs_mean={changed_vs_mean}".format(**result),flush=True)
    return result
