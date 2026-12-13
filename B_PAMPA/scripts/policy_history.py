"""B69. Reconstruct the realized cost of each change, separately within each donor."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import coverage_challenge as split
import policy_features as feat
import source_swap
import support_design as base

REPORTS = ("history_audit.csv","history_status.json")


def eligible(origin,other):
    """Only structures and identifiers are needed to purge cross-study overlap."""
    _,menus,ids = origin
    _,targets,tids = other
    clean = ~menus.backbone_id.isin(targets.backbone_id).to_numpy()
    counts = {"shared_backbone":int((~clean).sum())}
    for i,k in enumerate(("shared_graph","shared_id")):
        forbidden = set().union(*tids[i])
        good = np.array([forbidden.isdisjoint(s) for s in ids[i]],dtype=bool)
        counts[k] = int((~good).sum())
        clean &= good
    return clean,counts


def changes(gram,menus,y,q,orders):
    """One parent is one decision; the eight prefix costs are averaged within it."""
    idx = np.isin(np.arange(len(menus)),q)
    sizes = menus["size"].to_numpy()
    rows = np.flatnonzero(np.repeat(idx,sizes))
    view = menus.iloc[q].reset_index(drop=True).copy()
    view["left"] = np.cumsum(sizes[q])-sizes[q]
    if not np.array_equal(np.flatnonzero(idx),q) or np.any(idx[orders]):
        raise ValueError("Bad donor query")
    zero = np.zeros((len(y),1))
    starts = menus.left.to_numpy()
    pred,cols = {},[]
    for order in orders:
        for k in range(1,feat.K+1):
            key = tuple(order[:k])
            if key not in pred:
                a = starts[order[:k]]
                pred[key] = base.adjust(gram,zero,rows,a,a+1,y[a]-y[a+1])
            cols.append(pred[key])
    loss,_ = base.outcomes(y[rows],np.concatenate(cols,axis=1),view)
    loss = loss.reshape(len(q),len(orders),feat.K)
    diff = loss[:,0:1,:]-loss
    saved = np.maximum(diff,0.).mean(axis=2)
    lost = np.maximum(-diff,0.).mean(axis=2)
    if not np.allclose(saved-lost,diff.mean(axis=2),atol=1e-10,rtol=0):
        raise ValueError("Unbalanced history")
    return np.stack((saved.T,lost.T),axis=2)


def path(out,name):
    return out/(name+"_history_local.npz")


def collect(out,source,frame,menus,clean,meta,manifest):
    gram = base.design_matrix(frame[source_swap.STRUCTURE])
    y = frame.variant_y.to_numpy(dtype=float)
    rng = np.random.default_rng(feat.SEED+41)
    x,truth,permuted,weights = [],[],[],[]
    counts = np.zeros(len(menus),dtype=int)
    skipped = 0
    n_examples = 0
    for j in range(100):
        data = feat.get(out,manifest,source,j)
        q,orders = data["q"],data["orders"]
        used = np.flatnonzero(clean[q])
        actions = np.flatnonzero(np.all(clean[orders],axis=1))
        if len(used)==0 or len(actions)<2 or actions[0]!=0:
            skipped += 1
            continue
        q = q[used]
        orders = orders[actions]
        result = changes(gram,menus,y,q,orders)
        # Compare each alternative to the greedy reference, whose saving and
        # cost are analytically zero. Shuffle actions jointly within each fold.
        features = data["x"][actions[1:]][:,used,:]
        shape = features.shape
        if result[0].any() or not np.isfinite(result).all():
            raise ValueError("Anchor not neutral")
        actual = result[1:]
        x.append(features.reshape(-1,shape[2]))
        truth.append(actual.reshape(-1,2))
        permuted.append(actual[rng.permutation(len(actual))].reshape(-1,2))
        counts[q] += 1
        weights.append((q,shape[0]))
        n_examples += len(q)*shape[0]
        if j%25==24:
            print(f"B69 {source} {j+1}/100 historical folds",flush=True)
    if not x or not np.any(counts>0):
        raise ValueError("No disjoint histories for "+source)
    # Each retained parent contributes the same total weight regardless of
    # action multiplicity or the number of purged layouts.
    mass = np.concatenate([np.tile(1./(counts[q]*k),k) for q,k in weights])
    if not np.isclose(mass.sum(),np.count_nonzero(counts)) or len(mass)!=n_examples:
        raise ValueError("Incorrect historical weights")
    np.savez(path(out,source),x=np.concatenate(x),truth=np.concatenate(truth),
             permuted=np.concatenate(permuted),weight=mass,source=np.array(source))
    return dict(source=source,retained=int(np.count_nonzero(counts)),eligible=int(clean.sum()),
                parents=len(clean),skipped_folds=skipped,examples=n_examples,**meta)


def main(out:Path,threads:int):
    manifest = json.loads((out/feat.REPORTS[1]).read_bytes())
    if manifest["status"]!="OK" or tuple(manifest["features"])!=feat.FEATURES:
        raise ValueError("Invalid proposal metadata")
    frames = feat.load_inputs()
    audits = []
    with threadpool_limits(limits=threads):
        for name,(frame,menus,_) in frames.items():
            target, = [s for s in frames if s!=name]
            clean,meta = eligible(frames[name],frames[target])
            audits.append(dict(target=target,**collect(out,name,frame,menus,clean,meta,manifest)))
    pd.DataFrame(audits).to_csv(out/REPORTS[0],index=False)
    result = dict(status="OK",sources=len(audits),examples=sum(a["examples"] for a in audits),
                  retained=sum(a["retained"] for a in audits))
    split.write(out/REPORTS[1],dict(**result,by_source=audits,proposal_sha256=split.sha(out/feat.REPORTS[1]),
        history={s:split.sha(path(out,s)) for s in frames},
        note="Training instances share parents, measurements and layouts. Never use their count for inference."))
    print("B_HISTORY_OK sources={sources} retained={retained} examples={examples}".format(**result),flush=True)
    return result
