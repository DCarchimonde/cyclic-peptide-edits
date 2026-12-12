"""B_31. Exact within-pair direction sensitivity on the locked B_28 purchases.

Each of the eight measured two-site panels keeps its two original values.
The 256 joint assignments include the observed order and its full reverse.
Each assignment applies to the entire test fold at once. These are conditional
perturbations, not independent measurements or a significance test.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import block_diag, helmert
from threadpoolctl import threadpool_limits

import coverage_challenge as split
import heldout_design as design
import source_swap
import support_design as base


ARMS = ("cover_gap_binary", "query_trace_binary")
N = 8
MASKS = 2**N
EPS = 1e-7
GROUP = ["target", "rep", "block", "policy"]


def _read(out):
    ids = {key:str for key in design.KEYS}
    scores = pd.read_csv(out/"heldout_parents.csv.gz",dtype=ids,float_precision="round_trip")
    orders = pd.read_csv(out/"heldout_purchases.csv.gz",dtype=ids)
    scores = scores.loc[scores.budget.eq(16) & scores.policy.isin((*ARMS,"cold"))]
    orders = orders.loc[orders.policy.isin(ARMS)]
    if (len(scores)!=sum(base.SOURCES.values())*20*3 or len(orders)!=len(base.SOURCES)*20*5*2*N
            or scores.duplicated(["target","rep","group_id","policy"]).any()
            or orders.duplicated(GROUP+["order"]).any()
            or not np.isfinite(scores[["loss","hit"]].to_numpy(float)).all()):
        raise ValueError("Incomplete B_28 primary-budget replay tables")
    return ({k:v for k,v in scores.groupby(GROUP,sort=False)},
            {k:v for k,v in orders.groupby(GROUP,sort=False)})


def _expected(rows,view):
    ref = rows.set_index("group_id",verify_integrity=True)
    if len(rows)!=len(view):
        raise ValueError("Unexpected held-out count")
    ref = ref.loc[view.group_id.astype(str).to_numpy()]
    if (any(not np.array_equal(ref[c].to_numpy(),view[c].astype(str).to_numpy())
            for c in design.KEYS if c!="group_id")
            or not np.array_equal(ref.options.to_numpy(),view["size"].to_numpy())):
        raise ValueError("Changed B_28 test identities")
    return ref[["loss","hit"]].to_numpy(float)


def _donors(order,menus,pool):
    bill = order.sort_values("order")
    if not np.array_equal(bill.order.to_numpy(),np.arange(1,N+1)):
        raise ValueError("Expected exactly eight ordered purchases")
    idx = pd.Index(menus.group_id.astype(str)).get_indexer(bill.group_id.to_numpy())
    if not np.isin(idx,pool).all():
        raise ValueError("Purchase outside the isolated B_28 donor pool")
    chosen = menus.iloc[idx]
    if (chosen.backbone_id.nunique()!=N or not chosen["size"].eq(2).all()
            or any(not np.array_equal(bill[c].to_numpy(),chosen[c].astype(str).to_numpy())
                   for c in design.KEYS)):
        raise ValueError("Purchase does not reproduce the B_28 menu")
    left = chosen.left.to_numpy()
    return np.column_stack([left,left+1]).ravel()


def _forecasts(gram,prior,q,paid,values):
    # The same centered residual update as measure_reuse.reuse. B_28 has
    # excluded every test backbone before design, so all rows share one solve.
    h = np.sqrt(2.)*block_diag(*(helmert(2,full=False) for _ in range(N)))
    cross = gram[np.ix_(q,paid)] @ h.T
    system = h @ gram[np.ix_(paid,paid)] @ h.T + base.RIDGE*np.eye(N)
    pair = values.reshape(N,2)
    swaps = ((np.arange(MASKS)[:,None] >> np.arange(N)) & 1).astype(bool)
    labels = np.where(swaps[:,:,None],pair[None,:,::-1],pair[None,:,:]).reshape(MASKS,2*N)
    mean_labels = np.repeat(pair.mean(axis=1),2)
    residuals = h @ (np.vstack([labels,mean_labels]).T - prior[paid,None])
    adjusted = prior[q,None] + cross @ np.linalg.solve(system,residuals)
    # The mean score over all label directions must equal the flat-label score.
    # Ranking is nonlinear, so we score every column before averaging losses.
    if not np.allclose(adjusted[:,:MASKS].mean(axis=1),adjusted[:,MASKS],atol=1e-10,rtol=0):
        raise ValueError("Unbalanced panel orientations")
    return adjusted


def _fold(tag,view,q,paid,policy,gram,prior,truth,expected,cold):
    forecasts = _forecasts(gram,prior,q,paid,truth[paid])
    loss,hit = base.outcomes(truth[q],forecasts,view)
    actual = np.column_stack((loss[:,0],hit[:,0]))
    err = np.abs(actual-expected)
    ties = int(np.count_nonzero(truth[paid[::2]]==truth[paid[1::2]]))
    row = dict(**tag,policy=policy,parents=len(view),exact_ties=ties,
               distinct_assignments=2**(N-ties),replay=int((err<=EPS).sum()),
               checks=err.size,max_abs_error=float(err.max()))
    for k,name,z in ((0,"regret",loss),(1,"hit",hit)):
        fold = z.mean(axis=0)
        row[name] = observed = fold[0]
        row["direction_mean_"+name] = fold[:MASKS].mean()
        row["reversed_"+name] = fold[MASKS-1]
        row["flat_"+name] = fold[MASKS]
        row["cold_"+name] = cold[:,k].mean()
        for ref in ("direction_mean","reversed","flat","cold"):
            row["delta_"+name+"_vs_"+ref] = observed-row[ref+"_"+name]
    return row


def _run(out,threads):
    scores,orders = _read(out)
    rows = []
    cold_checks = cold_replay = 0
    with threadpool_limits(limits=threads):
        data,archived = base.frozen_inputs()
        for idx,target in enumerate(base.SOURCES):
            frame = data.loc[data.source.eq(target)].reset_index(drop=True)
            menus = base.groups(frame,base.SOURCES[target])
            truth = frame.variant_y.to_numpy(float)
            priors = frame[list(base.PRIORS)].to_numpy(float)
            base.verify_cold(menus,truth,priors,archived)
            prior = frame.chem_site.to_numpy(float)
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            identity = design.identities(frame,menus)
            for tag,test,pool in design.layouts(idx,target,menus,identity,[]):
                key = (target,tag["rep"],tag["block"])
                q = np.flatnonzero(np.repeat(test,menus["size"].to_numpy()))
                view = menus.loc[test].copy()
                view["left"] = view["size"].cumsum()-view["size"]
                cold = np.column_stack(base.outcomes(truth[q],prior[q,None],view))
                cold_error = np.abs(cold-_expected(scores.pop((*key,"cold")),view))
                cold_checks += cold_error.size
                cold_replay += int((cold_error<=EPS).sum())
                for policy in ARMS:
                    paid = _donors(orders.pop((*key,policy)),menus,pool)
                    if (len(set(identity[3][paid]))!=16 or len(set(identity[4][paid]))!=16
                            or np.intersect1d(q,paid).size):
                        raise ValueError("Invalid independent measurement budget")
                    ref = _expected(scores.pop((*key,policy)),view)
                    rows.append(_fold(tag,view,q,paid,policy,gram,prior,truth,ref,cold))
            print(f"B31 {target} | all {MASKS} orientations per design",flush=True)
            del gram
    if scores or orders or len(rows)!=len(base.SOURCES)*20*5*len(ARMS):
        raise ValueError("Layouts changed since B_28")
    return pd.DataFrame(rows),cold_replay,cold_checks


def _summaries(table):
    fields = [c for c in table if "regret" in c or "hit" in c]
    results = []
    for (target,policy),g in table.groupby(["target","policy"],sort=False):
        counts = g.groupby("rep").parents.sum()
        if len(counts)!=20 or not counts.eq(base.SOURCES[target]).all():
            raise ValueError("Unexpected held-out parent weights")
        weighted = g[fields].mul(g.parents,axis=0)
        means = weighted.sum()/g.parents.sum()
        reps = weighted.groupby(g.rep).sum().div(counts,axis=0)
        record = dict(target=target,policy=policy,budget=16,parents=base.SOURCES[target],
                      occurrences=int(g.parents.sum()),folds=len(g),repeats=len(counts),
                      assignments_per_fold=MASKS,folds_with_tied_measurements=int(g.exact_ties.gt(0).sum()),
                      **means.to_dict())
        for ref in ("direction_mean","reversed","flat","cold"):
            record["lower_repeats_vs_"+ref] = int(reps["delta_regret_vs_"+ref].lt(-EPS).sum())
        results.append(record)
    return pd.DataFrame(results)


def main(out:Path,threads:int):
    out = Path(out)
    state = dict(status="REVIEW",budget=16,policies=list(ARMS),assignments_per_fold=MASKS,
                 scope="Within each fixed eight-panel purchase, exchange the two values within any subset of pairs. "
                       "The observed order is included. Average losses over masks, then weight folds by "
                       "test parents. Differences subtract the comparator. No hypothesis test.",
                 tolerance=EPS,code=split.sha(Path(__file__)))
    status = out/"heldout_status.json"
    manifest = json.loads(status.read_text(encoding="utf-8")) if status.is_file() else {}
    if manifest.get("status")=="OK":
        for name in ("heldout_parents.csv.gz","heldout_purchases.csv.gz"):
            if split.sha(out/name)!=manifest["sha256"][name]:
                raise ValueError("Changed B_28 archive: "+name)
        rows,cold_replay,cold_checks = _run(out,threads)
        rows.to_csv(out/"direction_folds.csv",index=False)
        checks = int(rows.checks.sum())
        replay = int(rows.replay.sum())
        state.update(replay=replay,checks=checks,cold_replay=cold_replay,cold_checks=cold_checks,
                     folds_by_policy=len(rows),sha256={f:split.sha(out/f) for f in (
                         "heldout_parents.csv.gz","heldout_purchases.csv.gz","heldout_status.json")})
        if replay==checks and cold_replay==cold_checks:
            result = _summaries(rows)
            result.to_csv(out/"direction_summary.csv",index=False)
            state.update(status="OK",lower_vs_direction_mean=int(result.delta_regret_vs_direction_mean.lt(-EPS).sum()),
                         comparisons=len(result))
        else:
            state.update(reason="B28_parent_replay_failed")
    else:
        state.update(reason="requires_B28_OK")
        pd.DataFrame(columns=GROUP+["parents","checks","replay"]).to_csv(out/"direction_folds.csv",index=False)
    if state["status"]!="OK":
        pd.DataFrame(columns=["target","policy","budget","parents"]).to_csv(out/"direction_summary.csv",index=False)
    split.write(out/"direction_status.json",state)
    print("B_DIRECTION_"+state["status"]+f" replay={state.get('replay',0)}/{state.get('checks',0)} "
          f"assignments={MASKS}",flush=True)
    return state
