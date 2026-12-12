"""B37. Separate useful and harmful reversals at equal acceptance counts."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
import cluster_review as audit
import coverage_challenge as split
import heldout_design as study
import support_design as base
import switch_guard as guard

SEED = 2026121337
EPS = guard.EPS


def weights(g):
    """Compare guards with the same number of changed choices in this fold.

    Expected scores under uniform random acceptance or a uniformly broken
    margin boundary tie need no Monte Carlo approximation.
    """
    change = g.changed.to_numpy(bool)
    stable = g.stable.to_numpy(bool)
    gap = g.gap.to_numpy(float)
    keep = change & stable
    n, k = int(change.sum()),int(keep.sum())
    random = change*(k/max(n,1))
    margin = np.zeros(len(g))
    if k:
        boundary = np.sort(gap[change])[-k]
        above = change & (gap>boundary)
        tie = change & (gap==boundary)
        margin[above] = 1.
        margin[tie] = (k-above.sum())/tie.sum()
    if (not np.isfinite(gap).all() or np.any(gap<0.)
            or not np.isclose(random.sum(),k) or not np.isclose(margin.sum(),k)
            or (margin<0.).any() or (margin>1.).any()):
        raise ValueError("Unequal numbers of accepted changes")
    return np.column_stack((random,margin))


def compare(g,interv,actions,summary,idx,name,cap,source):
    tag = dict(target=source,policy=name,budget=int(cap),primary=(name,cap)==guard.PRIMARY)
    g = g.reset_index(drop=True)
    win = g.cold_loss-g.full_loss
    if (g.duplicated(["rep","group_id"]).any() or len(g)!=base.SOURCES[source]*20
            or not g.groupby("group_id").size().eq(20).all()
            or not g.stable.eq(g.agree.eq(cap//2)).all()
            or g.groupby(["rep","block"]).ngroups!=100):
        raise ValueError("Incomplete decision grid")
    use = np.full((len(g),2),np.nan)
    for _,sub in g.groupby(["rep","block"]):
        use[sub.index] = weights(sub)
    if not np.isfinite(use).all():
        raise ValueError("Missing acceptance probabilities")
    states = {"unchanged":~g.changed,"accepted":g.changed & g.stable,"rejected":g.changed & ~g.stable}
    for key,mask in states.items():
        z = win[mask]
        actions.append(dict(**tag,decision=key,n=int(mask.sum()),total=len(g),share=mask.mean(),
                            helped=int((z>EPS).sum()),hurt=int((z<-EPS).sum()),
                            unchanged_loss=int((z.abs()<=EPS).sum()),
                            tied=int(((g.cold_tied | g.updated_tied) & mask).sum()),
                            gain_contribution=z.clip(lower=0).sum()/len(g),
                            harm_contribution=(-z).clip(lower=0).sum()/len(g),
                            net_gain=z.sum()/len(g),big_help=int((z>=audit.LARGE).sum()),
                            big_harm=int((z<=-audit.LARGE).sum())))
    if not np.isclose(win[states["accepted"]].sum()/len(g),g.cold_loss.mean()-g.guard_loss.mean(),rtol=0.,atol=EPS):
        raise ValueError("Action decomposition failed")
    metrics = {}
    for arm in ("cold","full","guard","half"):
        metrics[arm] = pd.DataFrame(dict(regret=g[arm+"_loss"],hit=g[arm+"_hit"],
                                         large_loss=g[arm+"_loss"].ge(audit.LARGE).astype(float)))
    for j,control in enumerate(("matched_random","matched_margin")):
        # Interpolate decision outcomes (including the binary event), never forecasts.
        metrics[control] = metrics["cold"]+(metrics["full"]-metrics["cold"]).mul(use[:,j],axis=0)
    group = g.groupby("group_id",sort=True)
    parents = group[["protocol_id","backbone_id"]].first()
    draws = {}
    if cap==16:
        for j,unit in enumerate(("protocol_id","backbone_id")):
            n = parents[unit].nunique()
            rng = np.random.default_rng([SEED,idx,j])
            draws[unit] = rng.multinomial(n,np.full(n,1/n),size=audit.DRAWS).astype(float)
    for control,ref in metrics.items():
        if control=="guard":
            continue
        delta = metrics["guard"]-ref
        d = delta.groupby(g.group_id,sort=True).mean()
        if not d.index.equals(parents.index) or not np.isfinite(d.to_numpy()).all():
            raise ValueError("Missing paired parent")
        key = dict(**tag,control=control,main_contrast=tag["primary"] and control=="full")
        summary.append(dict(**key,parents=len(d),regret=g.guard_loss.mean(),reference=ref.regret.mean(),
                            delta_regret=d.regret.mean(),delta_hit=d.hit.mean(),delta_large_loss=d.large_loss.mean(),
                            equal_library_delta=d.regret.groupby(parents.protocol_id).mean().mean(),
                            lower_layouts=int(delta.regret.groupby(g.rep).mean().lt(-EPS).sum())))
        for unit,samples in draws.items():
            audit.summarize(d,parents[unit],samples,dict(**key,cluster=unit),interv)


def main(out:Path,threads:int):
    meta = json.loads((out/"switch_status.json").read_text(encoding="utf-8"))
    path = out/guard.LEDGER
    if meta["status"]!="OK" or split.sha(path)!=meta["ledger_sha256"]:
        raise ValueError("Complete B36 first")
    g = pd.read_csv(path,dtype={k:str for k in study.KEYS},float_precision="round_trip")
    interv,actions,summary = [],[],[]
    with threadpool_limits(limits=threads):
        for idx,source in enumerate(base.SOURCES):
            part = g.loc[g.target.eq(source)]
            for (name,cap),sub in part.groupby(["policy","budget"]):
                compare(sub,interv,actions,summary,idx,name,cap,source)
    table = pd.DataFrame(summary)
    table.to_csv(out/"guard_effects.csv",index=False)
    pd.DataFrame(actions).to_csv(out/"guard_changes.csv",index=False)
    pd.DataFrame(interv).to_csv(out/"guard_clusters.csv",index=False)
    main_rows = table.loc[table.main_contrast]
    ok = len(main_rows)==2 and len(table)==120 and len(actions)==72 and len(interv)==240
    info = dict(status="OK" if ok else "REVIEW",groups=len(actions)//3,comparisons=len(table),
                matched="same count within each policy, budget, study, layout and fold",
                lower=int(main_rows.delta_regret.lt(-EPS).sum()) if ok else None,
                draws=audit.DRAWS,conditional=True,seed=SEED)
    split.write(out/"guard_status.json",info)
    print("B_GUARD_{status} comparisons={comparisons} lower={lower}/2".format(**info),flush=True)
    return info
