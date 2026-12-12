"""B_33. Estimate the random acquisition baseline over 32 new purchase streams.

All streams condition on exactly the same B_28 queries, folds and cold predictions.
Each stream first averages over the recorded layouts and parents of one study.
Its variation quantifies Monte Carlo error in random policy evaluation only.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import coverage_challenge as split
import heldout_design as design
import source_swap
import support_design as base

SEED = 2026121333
STREAMS = 32
CAPS = (4,8,16)
REPS = tuple(range(1,21))
COMPARE = ("kg_adaptive","kg_fixed","query_trace_binary","query_nearest_binary",
           "cover_gap_binary","cold")
POLICIES = (*design.POLICIES,"kg_fixed","kg_adaptive")
TOL = 1e-7


def _read(path):
    tab = pd.read_csv(path,dtype={k:str for k in design.KEYS},float_precision="round_trip")
    total = sum(base.SOURCES.values())*len(REPS)*len(CAPS)*len(POLICIES)
    if (len(tab)!=total or set(tab.target)!=set(base.SOURCES)
            or set(tab.budget)!=set(CAPS) or set(tab.policy)!=set(POLICIES)
            or tab[design.KEYS].isna().any().any() or tab.loss.lt(-TOL).any()
            or not tab.hit.between(0,1).all()
            or not np.isfinite(tab[["loss","hit"]].to_numpy()).all()):
        raise ValueError("B_33 requires all B_32 parent decisions, including every B_28 arm")
    return tab


def _align(tab,source,menus,idx):
    """Align every arm to the same (layout, parent) grid before any comparison."""
    sub = tab.loc[tab.target.eq(source)]
    keys = ["rep","group_id"]
    if (len(sub)!=len(menus)*len(REPS)*len(CAPS)*len(POLICIES)
            or sub.duplicated(["budget","policy",*keys]).any()):
        raise ValueError("Missing or duplicated B_32 query")
    index = pd.MultiIndex.from_product([REPS,menus.group_id.astype(str)],names=keys)
    blocks = np.stack([split.layout(menus,idx,r) for r in REPS])
    fixed = {k:np.tile(menus[k].astype(str).to_numpy(),len(REPS))
             for k in design.KEYS if k!="group_id"}
    fixed.update(block=blocks.ravel(),options=np.tile(menus["size"].to_numpy(),len(REPS)))
    aligned = {}
    for (cap,name),arm in sub.groupby(["budget","policy"],sort=False):
        if len(arm)!=len(index):
            raise ValueError("Incomplete B_32 policy")
        a = arm.set_index(keys).reindex(index)
        if any(not np.array_equal(a[k].to_numpy(),v) for k,v in fixed.items()):
            raise ValueError("B_32 test membership differs from B_28")
        aligned[cap,name] = a[["loss","hit"]].to_numpy(float).reshape(len(REPS),len(menus),2)
    if len(aligned)!=len(CAPS)*len(POLICIES):
        raise ValueError("Changed policy or budget set")
    return aligned


def _orders(tag,idx,pool,menus,identity):
    # B_28 samples a permutation of menus and keeps the first occurrence
    # of each backbone. This gives larger backbone families more opportunities.
    bb = menus.backbone_id.to_numpy()
    starts = menus.left.to_numpy()
    rep,block = tag["rep"],tag["block"]
    rows = []
    for stream in range(STREAMS+1):
        if stream==0:
            # Reconstruct the earlier random_binary arm for a replay check.
            # The B_28 margin tie breaker used one uniform per eligible menu.
            rng = np.random.default_rng([split.SEED,idx,rep,block,28])
            rng.random(len(pool))
        else:
            rng = np.random.default_rng([SEED,idx,rep,block,stream])
        first = {}
        for pos in rng.permutation(len(pool)):
            k = pool[pos]
            first.setdefault(bb[k],k)
            if len(first)==8:
                break
        chosen = np.asarray(list(first.values()),dtype=int)
        paid = np.column_stack([starts[chosen],starts[chosen]+1]).ravel()
        if (len(first)!=8 or len(set(identity[3][paid]))!=16
                or len(set(identity[4][paid]))!=16):
            raise ValueError("Random arm changed its molecular budget")
        rows.append(starts[chosen])
    return np.stack(rows)


def _score(gram,prior,y,q,left,view):
    # All test backbones were removed before acquisition. Every query
    # therefore uses every paid pair. Batch the B_21 contrast solves.
    right = left+1
    i,j = left[:,:,None],left[:,None,:]
    k = gram[i,j]-gram[i+1,j]-gram[i,j+1]+gram[i+1,j+1]
    system = k+base.RIDGE*np.eye(left.shape[1])
    rhs = y[left]-y[right]-(prior[left]-prior[right])
    beta = np.linalg.solve(system,rhs[:,:,None])[:,:,0]
    cross = gram[q[:,None,None],left]-gram[q[:,None,None],right]
    pred = prior[q,None]+np.einsum("qsk,sk->qs",cross,beta)
    return np.stack(base.outcomes(y[q],pred,view),axis=-1)


def _random(menus,frame,source,idx,aligned,frozen):
    y = frame.variant_y.to_numpy(float)
    priors = frame[list(base.PRIORS)].to_numpy(float)
    base.verify_cold(menus,y,priors,frozen)
    prior = priors[:,1]
    gram = base.design_matrix(frame[source_swap.STRUCTURE])
    identity = design.identities(frame,menus)
    sizes = menus["size"].to_numpy()
    archive = np.full((len(CAPS),len(REPS),len(menus),STREAMS+1,2),np.nan)
    for tag,test,pool in design.layouts(idx,source,menus,identity,[]):
        orders = _orders(tag,idx,pool,menus,identity)
        view = menus.loc[test].reset_index(drop=True).copy()
        view["left"] = np.cumsum(sizes[test])-sizes[test]
        q = np.flatnonzero(np.repeat(test,sizes))
        r = tag["rep"]-1
        for b,cap in enumerate(CAPS):
            archive[b,r,test] = _score(gram,prior,y,q,orders[:,:cap//2],view)
    if not np.isfinite(archive).all():
        raise ValueError("Incomplete paired random streams")
    cold = np.column_stack(base.outcomes(y,prior[:,None],menus))
    checks = matches = 0
    for b,cap in enumerate(CAPS):
        for name,values in (("cold",cold[None,:,:]),("random_binary",archive[b,:,:,0,:])):
            agree = np.isclose(aligned[cap,name],values,rtol=0.,atol=TOL)
            checks += agree.size
            matches += int(agree.sum())
    # The old random draw never contributes to the 32-stream estimate.
    return archive[:,:,:,1:,:],matches,checks


def _summarize(source,menus,aligned,random):
    summaries,draws = [],[]
    for b,cap in enumerate(CAPS):
        # random[b] axes are layout, parent, stream, and endpoint (loss/hit).
        observed = random[b]
        stream_means = observed.mean(axis=(0,1))
        stderr = stream_means.std(axis=0,ddof=1)/np.sqrt(STREAMS)
        baseline = observed.mean(axis=(0,2))
        mu = baseline.mean(axis=0)
        if not np.allclose(mu,stream_means.mean(axis=0),rtol=0.,atol=1e-10):
            raise ValueError("Stream and paired-parent estimates disagree")
        old = aligned[cap,"random_binary"].mean(axis=(0,1))
        for s,(loss,hit) in enumerate(stream_means,1):
            draws.append(dict(target=source,budget=cap,stream=s,layouts=len(REPS),
                              parents=len(menus),regret=loss,hit=hit))
        for method in COMPARE:
            arm = aligned[cap,method]
            parent = arm.mean(axis=0)
            d = parent-baseline
            delta = d.mean(axis=0)
            seed_diff = parent.mean(axis=0)-stream_means
            rep_diff = (arm-observed.mean(axis=2)).mean(axis=1)
            groups = pd.DataFrame(d,columns=["regret","hit"]).groupby(menus.protocol_id)
            omit = (d.sum(axis=0)-groups.sum().to_numpy())/(len(d)-groups.size().to_numpy()[:,None])
            if (not np.allclose(delta,rep_diff.mean(axis=0),rtol=0.,atol=1e-10)
                    or not np.allclose(delta,seed_diff.mean(axis=0),rtol=0.,atol=1e-10)
                    or not np.isfinite(omit).all()):
                raise ValueError("Unpaired comparison or missing evaluation library")
            summaries.append(dict(target=source,budget=cap,policy=method,paid=0 if method=="cold" else cap,
                primary=cap==16 and method=="kg_adaptive",parents=len(menus),libraries=groups.ngroups,
                layouts=len(REPS),streams=STREAMS,regret=parent[:,0].mean(),hit=parent[:,1].mean(),
                random_regret=mu[0],random_hit=mu[1],delta_regret=delta[0],delta_hit=delta[1],
                mcse_regret=stderr[0],mcse_hit=stderr[1],
                original_random_regret=old[0],original_random_hit=old[1],
                original_minus_mean_regret=old[0]-mu[0],original_minus_mean_hit=old[1]-mu[1],
                lower_streams=int((seed_diff[:,0]<-TOL).sum()),
                lower_layouts=int((rep_diff[:,0]<-TOL).sum()),
                parents_lower=int((d[:,0]<-TOL).sum()),parents_higher=int((d[:,0]>TOL).sum()),
                parents_tied=int((np.abs(d[:,0])<=TOL).sum()),
                library_equal_delta=groups.mean().regret.mean(),
                backbone_equal_delta=pd.Series(d[:,0]).groupby(menus.backbone_id).mean().mean(),
                omit_min=omit[:,0].min(),omit_max=omit[:,0].max(),
                omit_hit_min=omit[:,1].min(),omit_hit_max=omit[:,1].max()))
    return summaries,draws


def main(out:Path,threads:int):
    out = Path(out)
    path = out/"kg_parents.csv.gz"
    tab = _read(path)
    reports,draws = [],[]
    replay = checks = 0
    with threadpool_limits(limits=threads):
        data,frozen = base.frozen_inputs()
        for idx,source in enumerate(base.SOURCES):
            frame = data.loc[data.source.eq(source)].reset_index(drop=True)
            menus = base.groups(frame,base.SOURCES[source])
            aligned = _align(tab,source,menus,idx)
            random,passed,planned = _random(menus,frame,source,idx,aligned,frozen)
            replay += passed
            checks += planned
            if passed==planned:
                summary,streams = _summarize(source,menus,aligned,random)
                reports.extend(summary)
                draws.extend(streams)
            print(f"B_33 {source} replay={passed}/{planned} streams={STREAMS}",flush=True)
    ok = replay==checks==sum(base.SOURCES.values())*len(REPS)*len(CAPS)*4
    if ok and (len(reports)!=36 or len(draws)!=192):
        raise ValueError("Incomplete B_33 summaries")
    if not ok:
        reports,draws = [],[]
    summary = pd.DataFrame(reports) if reports else pd.DataFrame(columns=["target","budget","policy"])
    repeat = pd.DataFrame(draws) if draws else pd.DataFrame(columns=["target","budget","stream"])
    summary.to_csv(out/"random_summary.csv",index=False)
    repeat.to_csv(out/"random_repeats.csv",index=False)
    result = dict(status="OK" if ok else "REVIEW",seed=SEED,streams=STREAMS,layouts=len(REPS),
                  budgets=list(CAPS),primary="kg_adaptive",primary_budget=16,replay=replay,checks=checks,
                  lower=int(summary.loc[summary.primary,"delta_regret"].lt(-TOL).sum()) if ok else None,
                  input_sha256=split.sha(path),code_sha256=split.sha(Path(__file__)))
    split.write(out/"random_status.json",dict(**result,
        sign="Method minus mean random. Negative regret and positive hit differences favor the method.",
        rule="Permute eligible menus and keep the first eight distinct backbones. Use nested prefixes.",
        pairing="Compare each parent after averaging over 20 layouts and, for random, 32 new independent streams.",
        replay_scope="All random_binary and cold parent losses and hits, every layout and budget. Original stream excluded.",
        uncertainty="MCSE is the standard error of the 32 random stream means, conditional on the same fixed designs. "
                    "Omissions reweight evaluation parents only. Neither measures external study uncertainty."))
    print("B_RANDOM_{status} replay={replay}/{checks} lower={lower}/2".format(**result),flush=True)
    return result
