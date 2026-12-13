"""B75. Lock two-molecule batches for projected and ordinary information designs."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import coverage_challenge as split
import heldout_design as study
import panel_geometry as geom
import policy_features as feat
import policy_orders as old
import source_swap
import support_design as base

REPORTS = ("panel_designs.csv","panel_orders.json")
FROZEN = "panel_plans_local.json"
PREV = "ea806260d3c30c63c9932075f4920ae1c422bbf8b6ff7eda7f778705ff400807"
PRIMARY = "projected_panels"
CONTROLS = geom.SEALED
METHODS = (PRIMARY,"projected_pairs","projected_binary","volume_pairs","volume_panels",*CONTROLS)


def archived():
    root = base.ROOT.parent/"runs"
    for f in sorted(root.glob("policy-experiment_*/"+old.FROZEN),reverse=True):
        if f.is_file():
            lf = f.read_bytes().replace(b"\r\n",b"\n")
            if PREV in (hashlib.sha256(lf).hexdigest(),hashlib.sha256(lf.replace(b"\n",b"\r\n")).hexdigest()):
                return json.loads(lf)
    raise FileNotFoundError("Restore B70 policy_plans_local.json in the original runs/policy-experiment_* folder")


def preflight():
    if (base.SOURCES!={"2020_Townsend":636,"2021_Kelly":458} or
        study.REPS!=tuple(range(1,21)) or study.NBUY!=8 or base.RIDGE!=geom.RIDGE or
        source_swap.STRUCTURE!=["pair_id","parent_smiles","variant_smiles","parent_n_idx"]):
        raise ValueError("Changed study layout, budget, feature set or ridge")


def fold(gram,menus,test,pool,ids,tag,record,diagnostics):
    if (record["test"]!=np.flatnonzero(test).tolist() or
            record["rep"]!=tag["rep"] or record["block"]!=tag["block"]):
        raise ValueError("Different B70 query composition")
    size = menus["size"].to_numpy()
    owner = np.repeat(np.arange(len(menus)),size)
    left = menus.left.to_numpy()
    bb = pd.factorize(menus.backbone_id,sort=True)[0]
    eligible = geom.eligible(menus,test,pool,ids)
    q = np.flatnonzero(test[owner])
    support = np.flatnonzero(np.isin(owner,eligible))
    all_groups = {int(i):list(range(int(left[i]),int(left[i]+size[i]))) for i in eligible}
    binary_groups = {int(i):all_groups[int(i)] for i in pool}
    if len(set(bb[pool]))<study.NBUY or set(q).intersection(support):
        raise ValueError("Insufficient or overlapping reference pool")
    projected = geom.projection(gram,owner,q,support)
    plans = {}
    for name in METHODS[:5]:
        k = projected if name.startswith("projected") else gram
        groups = binary_groups if name=="projected_binary" else all_groups
        purchase,score = geom.plan(k,owner,bb,groups,name.endswith("_panels"))
        plans[name] = purchase
        paid,multiplicity = np.unique(owner[purchase],return_counts=True)
        diagnostics.append(dict(**tag,method=name,queries=int(test.sum()),eligible_binary=len(pool),
            eligible_larger=len(eligible)-len(pool),paid_parents=len(paid),purchased=len(purchase),
            extended=int((multiplicity>2).sum()),from_larger=int((size[paid]>2).sum()),
            contrasts=int(len(purchase)-len(paid)),prefix_mean=score,
            first_extension=next((e for e in range(2,17,2)
                if np.max(np.unique(owner[purchase[:e]],return_counts=True)[1])>2),None)))
    original = {name:np.asarray(record["orders"][name],dtype=int) for name in CONTROLS}
    study._checked_orders(menus,test,pool,original,ids,tag)
    for name,schedule in original.items():
        starts = left[schedule]
        plans[name] = np.column_stack((starts,starts+1)).ravel()
    if tuple(plans)!=METHODS:
        raise ValueError("Method order changed")
    geom.check(menus,test,pool,ids,plans)
    return dict(rep=record["rep"],block=record["block"],test=record["test"],
                orders={k:v.tolist() for k,v in plans.items()})


def main(out:Path,threads:int):
    preflight()
    previous = archived()
    frames = feat.load_inputs()
    diag,plans = [],{}
    with threadpool_limits(limits=threads):
        for idx,(name,(frame,menus,ids)) in enumerate(frames.items()):
            if previous[name]["pair_ids"]!=frame.pair_id.tolist():
                raise ValueError("Different option order")
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            schedules = []
            layouts = study.layouts(idx,name,menus,ids,[])
            for j,((tag,test,pool),prior) in enumerate(zip(layouts,previous[name]["folds"],strict=True),1):
                schedules.append(fold(gram,menus,test,pool,ids,tag,prior,diag))
                if j%10==0:
                    print(f"B75 {name} {j}/100 folds locked",flush=True)
            if len(schedules)!=100:
                raise ValueError("Missing design")
            plans[name] = dict(pair_ids=frame.pair_id.tolist(),folds=schedules)
            del gram
    split.write(out/FROZEN,plans)
    pd.DataFrame(diag).to_csv(out/REPORTS[0],index=False)
    if len(diag)!=1000:
        raise ValueError("Missing design diagnostics")
    result = dict(status="OK",folds=200,designs=len(diag),
        extended=sum(r["method"]==PRIMARY and r["extended"]>0 for r in diag))
    split.write(out/REPORTS[1],dict(**result,methods=METHODS,core_inputs=base.ARCHIVE,
        plans_sha256=split.sha(out/FROZEN),diagnostics_sha256=split.sha(out/REPORTS[0]),
        previous_sha256=PREV,search_width=geom.WIDTH,spare_states=2,
        rule="Lock all variant row indices before scoring. No outcome enters the five new designs."))
    print("B_PANEL_ORDERS_OK folds={folds} designs={designs} extended={extended}/200".format(**result),flush=True)
    return result
