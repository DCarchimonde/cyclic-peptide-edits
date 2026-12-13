"""B44. Use a fixed number of Kelly pairs to revise the Thorpe forecasts.

The two query parents share one acquisition order per policy. All three
budgets are prefixes of that order. The queries contribute structures and
frozen predictions only. Evaluate their published measurements separately.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import external_transfer as external
import heldout_design as study
import support_challenge as controls
import support_design as base
import thorpe_panels as source

POLICIES = ("query_trace_binary", "query_nearest_binary")
BUDGETS = (4, 8, 16)
PRIMARY = "query_trace_binary_16"
INPUT = "thorpe_structure_only.csv"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def queries(out):
    meta = json.loads((out/"thorpe_predict_status.json").read_text(encoding="utf-8"))
    if meta["status"]!="OK" or meta["assay_labels_used"]!=0 or meta["sha256"][INPUT]!=sha(out/INPUT):
        raise ValueError("Missing or changed B41 forecasts")
    raw = pd.read_csv(out/INPUT, dtype=str, keep_default_na=False)
    keys = ["parent","candidate"]
    prior = raw.loc[raw.model.eq("chem_site")].set_index(keys, verify_integrity=True)
    graphs,sites = source.build()
    pairs = [(s["parent"],s["variant"]) for s in sites]
    if (pairs!=[("4.5","4.3"),("4.5","4.4"),("5.5","5.3"),("5.5","5.4")]
            or set(prior.index)!=set(pairs)):
        raise ValueError("Incomplete or unexpected B41 query identities")
    for p,c in pairs:
        row = prior.loc[(p,c)]
        if (row.parent_graph!=source.identity(graphs[p]) or row.candidate_graph!=source.identity(graphs[c])
                or row.checkpoint_sha256!=meta["checkpoints"]["chem_site"]):
            raise ValueError("Mismatched B41 graph or checkpoint")
    scores = prior.reindex(pd.MultiIndex.from_tuples(pairs,names=keys)).predicted_delta.to_numpy(float)
    if not np.isfinite(scores).all():
        raise ValueError("Nonfinite B41 prior")
    frame = pd.DataFrame([dict(pair_id=s["variant"],group_id=s["parent"],
                               parent_smiles=graphs[s["parent"]],variant_smiles=graphs[s["variant"]],
                               parent_n_idx=s["parent_n_idx"]) for s in sites])
    return frame,scores,graphs


def clean_pool(donors,menus,identity,targets):
    # B28 excludes inconsistent graph identities among donors. Explicitly
    # compare structures across publications because their IDs use different keys.
    eligible = identity[2] & menus["size"].eq(2).to_numpy()
    test_graphs = {source.keys(g)[1] for g in targets.values()}
    test_backbones = {source.keys(source.stripped(g))[1] for g in targets.values()}
    if len(test_backbones)!=1:
        raise ValueError("Expected one shared Thorpe backbone")
    exclude = set()
    for r in donors.itertuples(index=False):
        if r.backbone_id in exclude:
            continue
        if any(plain in test_graphs or source.keys(source.stripped(graph))[1] in test_backbones
               for graph,plain in map(source.keys,(r.parent_smiles,r.variant_smiles))):
            exclude.add(r.backbone_id)
    pool = np.flatnonzero(eligible & ~menus.backbone_id.isin(exclude).to_numpy())
    if menus.iloc[pool].backbone_id.nunique()<study.NBUY:
        raise ValueError("Insufficient distinct Kelly calibration backbones")
    return pool,len(exclude)


def main(out:Path,threads:int):
    out = Path(out)
    if any((out/f).exists() for f in ("analog_scores.csv","analog_orders.csv","analog_status.json")):
        raise ValueError("B44 requires fresh prediction paths")
    if study.NBUY!=8 or study.BUDGETS!=BUDGETS or external.DONOR!="2021_Kelly" or threads<1:
        raise ValueError("Unexpected calibration protocol")
    query,prior,graphs = queries(out)
    with threadpool_limits(limits=threads):
        donor,groups,initial = external.donor_panel()
        identity = study.identities(donor,groups)
        pool,excluded = clean_pool(donor,groups,identity,graphs)
        q = len(donor)+np.arange(len(query))
        structures = pd.concat([donor[external.STRUCTURE],query[external.STRUCTURE]],ignore_index=True)
        gram = base.design_matrix(structures)
        all_prior = np.r_[initial,prior]
        # The selection API uses the query mask and these structural menu fields.
        cols = ["left","size","backbone_id"]
        extra = pd.DataFrame(dict(left=q[::2],size=2,backbone_id="thorpe_shared"))
        menus = pd.concat([groups[cols],extra],ignore_index=True)
        test = np.arange(len(menus))>=len(groups)
        sim = controls.parent_similarity(structures,menus)
        plans = study.plans(menus,test,pool,gram,all_prior,sim,np.random.default_rng(2026121344))
        fixed = {k:plans[k] for k in POLICIES}
        orders = study._checked_orders(groups,test[:len(groups)],pool,fixed,identity,dict(donor=external.DONOR))
        # Only after both full orders are frozen do purchased outcomes enter.
        records = []
        for name,order in fixed.items():
            for cap in BUDGETS:
                selected = order[:cap//2]
                left = groups.left.to_numpy()[selected]
                idx = np.column_stack((left,left+1)).ravel()
                if (len(set(idx))!=cap or set(idx)&set(q) or len(set(identity[3][idx]))!=cap
                        or len(set(identity[4][idx]))!=cap):
                    raise ValueError("Invalid purchase prefix")
                paid = donor.iloc[idx].variant_y.to_numpy(float)
                estimates = base.adjust(gram,all_prior[:,None],q,left,left+1,paid[::2]-paid[1::2])[:,0]
                if not np.isfinite(estimates).all():
                    raise ValueError("Nonfinite transferred forecast")
                for row,value in zip(query.itertuples(index=False),estimates,strict=True):
                    records.append(dict(parent=row.group_id,candidate=row.pair_id,model=f"{name}_{cap}",
                                        predicted_delta=float(value)))
    table = pd.DataFrame(records)
    if len(table)!=24 or table.duplicated(["parent","candidate","model"]).any() or len(orders)!=16:
        raise ValueError("Incomplete external forecasts or order records")
    table.to_csv(out/"analog_scores.csv",index=False)
    pd.DataFrame(orders).to_csv(out/"analog_orders.csv",index=False)
    result = dict(status="OK",primary=PRIMARY,parents=2,shared_backbones=1,forecasts=len(table),
                  donor=external.DONOR,pool=len(pool),excluded_backbones=excluded,
                  budgets=list(BUDGETS),target_labels_used=0,prior="chem_site",input_sha256=sha(out/INPUT),
                  sha256={f:sha(out/f) for f in ("analog_scores.csv","analog_orders.csv")})
    (out/"analog_status.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("B_ANALOG_OK parents=2 forecasts=24 target_labels_used=0",flush=True)
    return result
