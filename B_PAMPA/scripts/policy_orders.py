"""B70. Use only the opposite study's history to score a target's structural actions."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import sklearn
from sklearn.ensemble import ExtraTreesRegressor
from threadpoolctl import threadpool_limits

import choice_orders as old
import coverage_challenge as split
import heldout_design as study
import policy_features as feat
import policy_history as hist
import support_design as base

REPORTS = ("policy_decisions.csv","policy_orders.json","policy_features.csv")
FROZEN = "policy_plans_local.json"
PRIMARY = "learned_swap"
CONTROLS = feat.CONTROLS
METHODS = (PRIMARY,"learned_anchors","permuted_swap","single_swap",*CONTROLS)
PARAMS = dict(n_estimators=64,max_features=.75,min_samples_leaf=96,max_depth=9,random_state=680071,n_jobs=1)


def fit(out,source,target,manifest):
    if source==target or {source,target}!=set(base.SOURCES):
        raise ValueError("Invalid training direction")
    path = hist.path(out,source)
    if split.sha(path)!=manifest["history"][source]:
        raise ValueError("Unexpected donor history")
    with np.load(path,allow_pickle=False) as bank:
        if str(bank["source"].item())!=source:
            raise ValueError("Incorrect donor file")
        x,w = bank["x"],bank["weight"]
        if x.shape!=(len(w),len(feat.FEATURES)) or np.min(w)<=0:
            raise ValueError("Invalid training history")
        models = []
        for field in ("truth","permuted"):
            print(f"B70 {source} -> {target} fit {field}",flush=True)
            model = ExtraTreesRegressor(**PARAMS)
            models.append(model.fit(x,bank[field],sample_weight=w))
    return models


def choose(x,orders,roots,models):
    # No target outcomes, donor outcomes, drug names or assay IDs as features.
    n,m,f = x.shape
    estimates = []
    for model in models:
        values = model.predict(x[1:].reshape(-1,f)).reshape(n-1,m,2)
        est = np.vstack((np.zeros((1,2)),values.mean(axis=1)))
        if not np.isfinite(est).all() or np.min(est)<0.:
            raise ValueError("Invalid estimated costs")
        estimates.append(est)
    saved,lost = estimates[0].T
    net = saved-lost
    null = estimates[1][:,0]-estimates[1][:,1]
    # Untrained analytic comparator on the very same proposals and prefixes.
    proxy = x[:,:,feat.FEATURES.index("candidate_sd")].mean(axis=1,dtype=float)
    anchors = np.flatnonzero((orders[:,None,:]==roots[None,:,:]).all(axis=-1).any(axis=1))
    if not np.array_equal(orders[0],roots[0]) or len(anchors)!=len(set(map(tuple,roots))):
        raise ValueError("Anchor is missing")
    best = int(np.argmax(net))
    selected = [best,int(anchors[np.argmax(net[anchors])]),int(np.argmax(null)),int(np.argmax(proxy))]
    return selected,dict(predicted_saved=float(saved[best]),predicted_lost=float(lost[best]),
        predicted_net=float(net[best]),anchor_net=float(net[selected[1]]),
        analytic_gain=float((proxy[selected[3]]-proxy[0])/np.sqrt(2*np.pi)))


def main(out:Path,threads:int):
    history = json.loads((out/hist.REPORTS[1]).read_bytes())
    manifest = json.loads((out/feat.REPORTS[1]).read_bytes())
    if (history["status"]!="OK" or history["proposal_sha256"]!=split.sha(out/feat.REPORTS[1])
            or tuple(manifest["controls"])!=CONTROLS or tuple(manifest["features"])!=feat.FEATURES):
        raise ValueError("Training or feature metadata has changed")
    frames = feat.load_inputs()
    plans,rows,features = {},[],[]
    with threadpool_limits(limits=threads):
        for idx,(target,(frame,menus,identity)) in enumerate(frames.items()):
            source, = [k for k in frames if k!=target]
            models = fit(out,source,target,history)
            for key,w,v in zip(feat.FEATURES,models[0].feature_importances_,models[1].feature_importances_,strict=True):
                features.append(dict(target=target,history=source,feature=key,importance=w,permuted_importance=v))
            folds = []
            for j,(tag,test,pool) in enumerate(study.layouts(idx,target,menus,identity,[])):
                data = feat.get(out,manifest,target,j)
                q = np.flatnonzero(test)
                if not np.array_equal(q,data["q"]):
                    raise ValueError("Feature membership mismatch")
                actions,controls = data["orders"],data["controls"]
                selected,summary = choose(data["x"],actions,controls[:2],models)
                orders = dict(zip(METHODS[:4],actions[selected],strict=True))
                orders.update(dict(zip(CONTROLS,controls,strict=True)))
                bills = study._checked_orders(menus,test,pool,orders,identity,tag)
                if len(bills)!=64 or tuple(orders)!=METHODS:
                    raise ValueError("Unexpected budget")
                rows.append(dict(**tag,history=source,queries=len(q),actions=len(actions),**summary,
                    off_anchor=not any(np.array_equal(orders[PRIMARY],k) for k in controls[:2]),
                    **{m:str(data["names"][k]) for m,k in zip(METHODS[:4],selected,strict=True)}))
                folds.append(dict(rep=tag["rep"],block=tag["block"],test=q.tolist(),orders=old.manifest(orders)))
            plans[target] = dict(pair_ids=frame.pair_id.tolist(),folds=folds)
            del models
    if len(rows)!=200 or any(r["target"]==r["history"] for r in rows):
        raise ValueError("Missing or self-trained folds")
    split.write(out/FROZEN,plans)
    pd.DataFrame(rows).to_csv(out/REPORTS[0],index=False)
    pd.DataFrame(features).to_csv(out/REPORTS[2],index=False)
    result = dict(status="OK",folds=len(rows),off_anchor=sum(r["off_anchor"] for r in rows))
    split.write(out/REPORTS[1],dict(**result,methods=METHODS,core_inputs=base.ARCHIVE,
        parameters=PARAMS,sklearn=sklearn.__version__,history_sha256=split.sha(out/hist.REPORTS[1]),
        plans_sha256=split.sha(out/FROZEN),selection_sha256=split.sha(out/REPORTS[0]),
        direction="Only the other development study supplies historical training responses.",
        objective="Maximize expected saving minus expected harm over parents and eight prefixes.",
        note="Importance is a fitted tree diagnostic only. Analytic gain uses a pairwise proxy for nonbinary menus."))
    print("B_POLICY_ORDERS_OK folds={folds} off_anchor={off_anchor}".format(**result),flush=True)
    return result
