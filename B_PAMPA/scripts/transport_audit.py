"""B92. Hindsight check of single-reference utility after B89 locks and scores.

No per-reference scores, winning IDs or structures are exported.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from threadpoolctl import threadpool_limits

import coverage_challenge as split
import heldout_design as study
import policy_features as feat
import query_design as query
import source_swap
import support_design as base
import transport_moments as fit
import transport_orders as design
import transport_readout as readout

REPORTS = ("moment_folds.csv","moment_audit.csv","moment_audit_status.json")


def rank_corr(x,y):
    a,b = rankdata(x),rankdata(y)
    a,b = a-a.mean(),b-b.mean()
    scale = np.linalg.norm(a)*np.linalg.norm(b)
    return float(a@b/scale) if scale>0 else None


def fold(gram,menus,test,pool,indices,bank,y,orders,observed,tag):
    owner,u,v,ref,_ = indices
    i,j = np.flatnonzero(test[owner]),np.searchsorted(ref,pool)
    size = menus["size"].to_numpy()
    count = size[owner[i]]
    w = np.where(count==2,1.,3./(count*(count-1)))/test.sum()
    a = menus.left.to_numpy()[pool]
    c = query.contrast_kernel(gram,u[i],v[i],a,a+1)
    var = gram[a,a]+gram[a+1,a+1]-2*gram[a,a+1]+base.RIDGE
    # With one purchase, decoder sign is sign(c) times sign(observed contrast).
    # Compare this proxy to the realized full-menu regret, including all ties.
    pred = {k:w@(np.sign(c)*h[np.ix_(i,j)]) for k,h in bank.items()}
    pred["geometry"] = w@np.abs(c)/np.sqrt(2*np.pi*var)
    pred["volume"] = var
    q = np.flatnonzero(np.repeat(test,size))
    view = menus.loc[test].reset_index(drop=True).copy()
    view["left"] = np.cumsum(size[test])-size[test]
    decoded = (gram[np.ix_(q,a)]-gram[np.ix_(q,a+1)])*((y[a]-y[a+1])/var)
    loss,_ = base.outcomes(y[q],decoded,view)
    for k,m in enumerate(design.METHODS):
        col = int(np.searchsorted(pool,orders[m][0]))
        if pool[col]!=orders[m][0] or not np.allclose(loss[:,col],observed[:,k],atol=1e-8,rtol=0):
            raise ArithmeticError("Different archived first-choice loss")
    one = loss.mean(axis=0)
    d = int(np.searchsorted(pool,orders["d_opt_binary"][0]))
    rows = []
    for key,est in pred.items():
        if not np.isfinite(est).all():
            raise ValueError("Invalid one-pair criterion")
        ix = int(np.argmax(est))
        rows.append(dict(**tag,queries=int(test.sum()),references=len(pool),objective=key,
             rank_correlation=rank_corr(est,-one),selected_loss=one[ix],greedy_loss=one[d],
             mean_pool_loss=one.mean(),gain_vs_greedy=one[d]-one[ix],
             same_as_greedy=ix==d,first_of_primary=int(pool[ix])==orders[design.PRIMARY][0]))
    return rows


def main(out:Path,threads:int):
    status = json.loads((out/readout.REPORTS[-1]).read_bytes())
    path = out/design.FROZEN
    commitment = json.loads((out/design.REPORTS[1]).read_bytes())
    info = json.loads((out/fit.REPORTS[1]).read_bytes())
    if (status["status"]!="OK" or status["plan_sha256"]!=split.sha(path) or
        commitment["model_sha256"]!=split.sha(out/fit.REPORTS[1])):
        raise ValueError("Missing or changed readout")
    plans = json.loads(path.read_bytes())
    rows,summary = [],[]
    with threadpool_limits(limits=threads):
        for idx,(name,(frame,menus,ids)) in enumerate(feat.load_inputs().items()):
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            y = frame.variant_y.to_numpy(float)
            indices = fit.indexing(menus,ids)
            archive = out/(name+"_losses_local.npz")
            if split.sha(archive)!=status["ledger_sha256"][name] or split.sha(fit.path(out,name))!=info["hashes"][name]:
                raise ValueError("Invalid outcome or moment ledger")
            with np.load(archive,allow_pickle=False) as ledger:
                values = ledger["values"][:,:,:,0,0]
            with np.load(fit.path(out,name),allow_pickle=False) as z:
                bank = {k:z[k] for k in ("real","null")}
            for (tag,test,pool),saved in zip(study.layouts(idx,name,menus,ids,[]),plans[name]["folds"],strict=True):
                obs = values[tag["rep"]-1,test]
                rows.extend(fold(gram,menus,test,pool,indices,bank,y,saved["orders"],obs,tag))
    df = pd.DataFrame(rows)
    for (name,key),part in df.groupby(["target","objective"]):
        valid = part.rank_correlation.notna()
        if len(part)!=100 or not part.groupby("rep").queries.sum().eq(base.SOURCES[name]).all():
            raise ValueError("Incomplete fold collection")
        summary.append(dict(target=name,objective=key,folds=len(part),rankable=int(valid.sum()),
            median_correlation=part.rank_correlation.median() if valid.any() else None,
            positive=int((part.rank_correlation>0).sum()),same_greedy=int(part.same_as_greedy.sum()),
            same_first_primary=int(part.first_of_primary.sum()),
            **{k:np.average(part[k],weights=part.queries) for k in
               ("selected_loss","greedy_loss","mean_pool_loss","gain_vs_greedy")}))
    if len(df)!=800 or len(summary)!=8:
        raise ValueError("Missing objectives")
    df.to_csv(out/REPORTS[0],index=False)
    pd.DataFrame(summary).to_csv(out/REPORTS[1],index=False)
    result = dict(status="OK",folds=200,replayed=200*len(design.METHODS))
    split.write(out/REPORTS[-1],dict(**result,sha256={k:split.sha(out/k) for k in REPORTS[:2]},
        note="After readout only. Spearman rank of first-pair utility against negative actual regret for "
             "every eligible reference. Undefined ranks are omitted and counted. Positive gains favor "
             "the single-step rule. The DP may deliberately choose another first pair. No selector is refit."))
    print("B_TRANSPORT_AUDIT_OK folds=200 replayed={replayed}".format(**result),flush=True)
    return result
