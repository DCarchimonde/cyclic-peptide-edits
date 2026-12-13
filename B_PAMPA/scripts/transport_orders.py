"""B88. Freeze nested reference purchases before scoring any new policy."""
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
import transport_search as search
import transport_moments as fit

PRIMARY = "transport_dp"
CONTROLS = ("conditional_swap","blind_swap","d_opt_binary","d_opt_exchange")
METHODS = (PRIMARY,"geometry_dp","shuffled_dp","transport_greedy","transport_volume","d_opt_dp",*CONTROLS)
REPORTS = ("transport_designs.csv","transport_orders.json")
FROZEN = "transport_plans_local.json"
PIN = "0007e0272e289a203b06e989f5edcc78b16fd29b71a31249003166bafa75bf9b"


def prior():
    for p in sorted((base.ROOT.parent/"runs").glob("pilot-experiment_*/pilot_plans_local.json"),reverse=True):
        if split.sha(p)==PIN:
            return json.loads(p.read_bytes())
    raise FileNotFoundError("Restore the RP79 B_PAMPA/runs/pilot-experiment_* directory with pilot_plans_local.json")


def estimate(gram,menus,index,test,pool,bank,anchor):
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
    real,null = [a[np.ix_(take,pos)] for a in bank]
    b = real*np.sqrt(np.diag(r))
    shuffled = null*np.sqrt(np.diag(r))
    geometry = c/np.sqrt(2*np.pi)
    chosen,greedy,info,shortlist = search.design(r,c,b,w,bb,roots)
    structure,_,sg,_ = search.design(r,c,geometry,w,bb,roots)
    broken,_,sb,_ = search.design(r,c,shuffled,w,bb,roots)
    # Strong controls have exactly the same learned shortlist and DP search.
    unit = w@np.maximum(np.sign(c)*real,0.)
    center = float(unit.mean())
    bonus = np.log((unit+center)/(2*center)) if center>0 else np.zeros(len(unit))
    weighted,sw = search.optimize(r,c,b,w,bb,shortlist,bonus=bonus)
    det,sd = search.optimize(r,c,b,w,bb,shortlist,bonus=np.zeros(len(unit)))
    if (sw["states"]!=sd["states"] or info["states"]!=sd["states"]
            or not set(roots.ravel()).issubset(set(shortlist))):
        raise ValueError("Unmatched determinant search")
    rows = (chosen,structure,broken,greedy,weighted,det)
    stats = dict(**info,geometry_states=sg["states"],null_states=sb["states"],
        total_states=3*info["states"]+sg["states"]+sb["states"],
        overlap_greedy=len(set(chosen)&set(roots[0])),overlap_exchange=len(set(chosen)&set(roots[1])),
        differs_geometry=not np.array_equal(chosen,structure),differs_null=not np.array_equal(chosen,broken),
        differs_det=not np.array_equal(chosen,det),differs_weighted=not np.array_equal(chosen,weighted),
        max_check=max(z["check"] for z in (info,sg,sb,sw,sd)))
    return {m:pool[v] for m,v in zip(METHODS[:6],rows,strict=True)},stats


def main(out:Path,threads:int):
    meta = json.loads((out/fit.REPORTS[1]).read_bytes())
    plans0 = prior()
    if (meta["status"]!="OK" or meta["core_inputs"]!=base.ARCHIVE or meta["directions"]!=2
        or meta["models"]!=fit.PARAM or study.NBUY!=search.K or base.RIDGE!=search.RIDGE
        or split.sha(out/fit.REPORTS[0])!=meta["report_sha256"] or set(plans0)!=set(base.SOURCES)):
        raise ValueError("Changed moment fit or inputs")
    rows,plans = [],{}
    with threadpool_limits(limits=min(threads,2)):
        for idx,(name,(frame,menus,ids)) in enumerate(feat.load_inputs().items()):
            p = fit.path(out,name)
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
                orders,stats = estimate(gram,menus,index,test,pool,bank,np.stack(list(anchors.values())))
                orders.update({m:np.array(old["orders"][m],dtype=int) for m in CONTROLS})
                bills = study._checked_orders(menus,test,pool,orders,ids,tag)
                if len(bills)!=80 or tuple(orders)!=METHODS:
                    raise ValueError("Unmatched policies or cost")
                folds.append(dict(rep=tag["rep"],block=tag["block"],test=old["test"],
                                  orders={m:jx.tolist() for m,jx in orders.items()}))
                rows.append(dict(**tag,donor=donor,queries=int(test.sum()),pool=len(pool),**stats))
                if j%10==0:
                    print(f"B88 {name} {j}/100 schedules locked",flush=True)
            plans[name] = dict(pair_ids=saved["pair_ids"],folds=folds)
    if len(rows)!=200 or any(row["target"]==row["donor"] for row in rows):
        raise ValueError("Incomplete or self-fitted scheduling")
    split.write(out/FROZEN,plans)
    pd.DataFrame(rows).to_csv(out/REPORTS[0],index=False)
    result = dict(status="OK",folds=len(rows),states=sum(r["total_states"] for r in rows),
                  changed_vs_det=sum(r["differs_det"] for r in rows),max_check=max(r["max_check"] for r in rows))
    split.write(out/REPORTS[1],dict(**result,plans_sha256=split.sha(out/FROZEN),methods=METHODS,
        core_inputs=base.ARCHIVE,selection_sha256=split.sha(out/REPORTS[0]),prior_sha256=PIN,
        model_sha256=split.sha(out/fit.REPORTS[1]),width=search.WIDTH,
        note="States count scored nonempty subsets across folds and objectives, including repeat evaluations. "
             "The two determinant DP comparators share the full primary shortlist. Controls selected by B80 "
             "using pilot measurements are loaded for replay only."))
    print("B_TRANSPORT_ORDERS_OK folds={folds} states={states} changed_vs_det={changed_vs_det}".format(**result),flush=True)
    return result
