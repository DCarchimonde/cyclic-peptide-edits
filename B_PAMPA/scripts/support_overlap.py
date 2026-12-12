"""B_20. Stress-test the B_18 study contrast at comparable structural support.

The external query_trace slate is fixed. Hungarian matching finds distinct local
panels with similar target response directions, independent of orientation.
The primary overlap subset requires BOTH structural calipers in every draw.
If there is no support, report missing estimates and never widen the calipers.
This is a retrospective balance diagnostic, not an estimate of a causal effect.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import rdBase
from scipy import __version__ as scipy_version
from scipy.optimize import linear_sum_assignment
from threadpoolctl import threadpool_limits

import query_design as design
import source_swap as swap
import support_challenge as challenge
import support_design as base


REFERENCE = base.ROOT / "budget_comparison/source_swap.csv"
BUDGET = 16
JOINT_LIMIT = 0.05
PROFILE_LIMIT = 0.05
SIGN_DRAWS = 128
NORM_WEIGHT = 0.01
EPS = 1e-12
ARMS = ("same", "other", "matched")
WIDTH = 1 + SIGN_DRAWS


def signature(cov, cross, qvar, weights):
    """Panel columns. Compare how one panel moves each normalized query contrast."""
    d = np.maximum(np.diag(cov), 0.)
    denom = np.maximum(qvar[:, None], 0.) * (d[None, :] + base.RIDGE)
    z = np.divide(cross, np.sqrt(denom), out=np.zeros_like(cross), where=denom > EPS)
    z *= np.sqrt(weights[:, None])
    # The feature kernel has unit or smaller diagonal and nonnegative similarity
    # for most pairs. The scale uses 2 as the squared distance at zero similarity.
    scale = np.log1p(d/base.RIDGE) / np.log1p(2./base.RIDGE)
    return z, scale


def assign(same, other, external, weights):
    """Rows are the 16 external panels. Columns are all admissible local panels."""
    z, a = signature(*same[1:], weights)
    remote, b = signature(*other[1:], weights)
    r = remote[:, external]
    # min(||r-z||^2, ||r+z||^2) is unchanged if either contrast is reversed.
    dist = (np.sum(r*r, axis=0)[:, None] + np.sum(z*z, axis=0)[None, :]
            - 2*np.abs(r.T @ z))
    cost = np.maximum(dist, 0.) + NORM_WEIGHT*(b[external, None] - a[None, :])**2
    row, chosen = linear_sum_assignment(cost)
    if not np.array_equal(row, np.arange(BUDGET)) or len(np.unique(chosen)) != BUDGET:
        raise ValueError("No full one-to-one assignment")
    return chosen, float(cost[row, chosen].mean())


def profile(plan, selected, weights):
    """B_18 variance reduction and best squared normalized similarity per query."""
    _, cov, cross, qvar = plan
    k = cross[:, selected]
    matrix = cov[np.ix_(selected, selected)] + base.RIDGE*np.eye(BUDGET)
    gain = weights @ np.sum(k*np.linalg.solve(matrix, k.T).T, axis=1)
    baseline = weights @ qvar
    den = np.maximum(qvar[:, None], 0.) * np.maximum(np.diag(cov)[selected], 0.)
    near = np.clip(np.divide(k*k, den, out=np.zeros_like(k), where=den > 1e-14), 0., 1.)
    return float(gain/baseline) if baseline > EPS else np.nan, near.max(axis=1)


def choose(gram, left, right_pool, u, v, weights):
    """All assignments and overlap checks precede any access to assay labels."""
    same = swap.select(gram, left, u, v, weights)
    other = swap.select(gram, right_pool, u, v, weights)
    a = np.asarray(same[0]["query_trace"], dtype=int)
    b = np.asarray(other[0]["query_trace"], dtype=int)
    c, cost = assign(same, other, b, weights)
    stats = dict(assignment_cost=cost)
    near = {}
    for arm, plan, ix in zip(ARMS, (same, other, same), (a,b,c), strict=True):
        if len(ix) != BUDGET or len(set(ix)) != BUDGET:
            raise ValueError("Duplicated support panel")
        stats[arm+"_joint"], near[arm] = profile(plan, ix, weights)
        stats[arm+"_nearest"] = float(weights @ near[arm])
    for label, arm in (("before","same"), ("after","matched")):
        stats["joint_gap_"+label] = abs(stats[arm+"_joint"] - stats["other_joint"])
        # Take absolute differences BEFORE averaging to prevent cancellation.
        stats["profile_gap_"+label] = float(weights @ np.abs(near[arm] - near["other"]))
    stats["joint_ok"] = stats["joint_gap_after"] <= JOINT_LIMIT
    stats["profile_ok"] = stats["profile_gap_after"] <= PROFILE_LIMIT
    stats["balanced"] = stats["joint_ok"] and stats["profile_ok"]
    return (a,b,c), stats


def predict_and_flip(gram, prior, q, left, y, signs):
    # The real column uses B_18's exact one-column solve. For the negative
    # controls keep the structure columns fixed and change only label signs.
    prediction = swap.predict(gram, prior, q, left, y)[:, 0]
    l = gram[np.ix_(left, left)] - gram[np.ix_(left, left+1)]
    r = gram[np.ix_(left+1, left)] - gram[np.ix_(left+1, left+1)]
    kernel = l - r + base.RIDGE*np.eye(BUDGET)
    response = (y[left] - y[left+1])[:, None] * signs
    cross = gram[np.ix_(q, left)] - gram[np.ix_(q, left+1)]
    return np.column_stack((prediction, cross @ np.linalg.solve(kernel, response)))


def draws(index, local_data, external_data, gram, out):
    frame, panels = local_data
    foreign, other = external_data
    name = swap.SOURCES[index]
    n = len(frame)
    sizes = panels["size"].to_numpy()
    basis, remote_basis = panels.backbone_id.to_numpy(), other.backbone_id.to_numpy()
    protocols = panels.protocol_id.to_numpy()
    starts, remote_starts = panels.left.to_numpy(), other.left.to_numpy() + n
    y = np.concatenate([frame.variant_y.to_numpy(float), foreign.variant_y.to_numpy(float)])
    prior = np.zeros((len(y),1))
    _, remote_pools = challenge.assignments("sublibrary_out", other, None)
    # Reuse a panel's sign across selections, held-out blocks and repeats.
    # A new independent set of signs for every appearance would spuriously narrow the controls.
    def sign_matrix(source_index, length):
        rng = np.random.default_rng([challenge.NEW_SEED,20,source_index])
        return rng.choice([-1.,1.], size=(length, SIGN_DRAWS))
    local_signs = sign_matrix(index,len(panels))
    remote_signs = sign_matrix(1-index,len(other))
    local_ids = panels.group_id.to_numpy()
    remote_ids = other.group_id.to_numpy()
    audit, outcomes = [], []
    balanced = np.zeros((base.REPEATS,len(panels)), dtype=bool)
    for rep in range(base.REPEATS):
        within_rng = np.random.default_rng([challenge.NEW_SEED, index, rep])
        blocks, pools = challenge.assignments("sublibrary_out", panels, within_rng)
        option_block = np.repeat(blocks, sizes)
        estimates = np.full((n, WIDTH*len(ARMS)+1), np.nan)
        estimates[:, -1] = 0.
        for fold in np.unique(blocks):
            held = blocks == fold
            q = np.flatnonzero(option_block == fold)
            banned = set(basis[held])
            local = swap.order_pool(pools, banned, within_rng)
            rng = np.random.default_rng([challenge.NEW_SEED,18,index,rep,int(fold)])
            remote = swap.order_pool(remote_pools,banned,rng)
            size = min(len(local),len(remote))
            local, remote = local[:size], remote[:size]
            if (size < BUDGET or len(set(basis[local])) != size or len(set(remote_basis[remote])) != size
                    or set(basis[local]) & banned or set(remote_basis[remote]) & banned
                    or set(protocols[local]) & set(protocols[held])):
                raise ValueError("Invalid B_18 calibration pools")
            u,v,w = design.query_contrasts(panels,held)
            chosen, info = choose(gram,starts[local],remote_starts[remote],u,v,w)
            balanced[rep,held] = info["balanced"]
            record = dict(target=name,protocol_id=protocols[held][0],parents=int(held.sum()),
                          repeat=rep,pool=size,**info)
            for j, (arm, ix) in enumerate(zip(ARMS,chosen,strict=True)):
                if arm == "other":
                    ids, left, signs = remote_ids, remote_starts, remote_signs
                    positions = remote[ix]
                else:
                    ids, left, signs = local_ids, starts, local_signs
                    positions = local[ix]
                record[arm+"_ids"] = "|".join(map(str,ids[positions]))
                estimates[q, j*WIDTH:(j+1)*WIDTH] = predict_and_flip(
                    gram,prior,q,left[positions],y,signs[positions])
            audit.append(record)
        outcomes.append(base.outcomes(y[:n], estimates, panels))
        if (rep+1) % 5 == 0:
            print(f"B_20 {name} overlap {rep+1}/{base.REPEATS}",flush=True)
    details = pd.DataFrame(audit)
    details.to_csv(out / f"{name}_overlap_design.csv.gz",index=False)
    return details, balanced, np.stack([x[0] for x in outcomes]), np.stack([x[1] for x in outcomes])


def summarize_contrast(name, scope, panels, loss, hit, include, local_arm):
    """Repeat means first, then equal parent weights over the retained population."""
    count = include.sum(axis=0)
    valid = count > 0
    subset = panels.loc[valid].reset_index(drop=True)
    row = dict(target=name,scope=scope,local_arm=local_arm,parents=len(subset),
               libraries=subset.protocol_id.nunique(),parent_draws=int(count.sum()),
               all_parents=len(panels),all_libraries=panels.protocol_id.nunique(),
               estimable=bool(valid.any()))
    if not valid.any():
        return row
    def avg(x):
        return (x*include).sum(axis=0)[valid]/count[valid]
    i = ARMS.index(local_arm)*WIDTH
    same, other = avg(loss[:,:,i]), avg(loss[:,:,WIDTH])
    same_hit, other_hit = avg(hit[:,:,i]), avg(hit[:,:,WIDTH])
    diff = pd.Series(same - other)
    by = diff.groupby(subset.protocol_id)
    row.update(local_regret=same.mean(),other_regret=other.mean(),d_regret=diff.mean(),
               local_hit=same_hit.mean(),other_hit=other_hit.mean(),d_hit=(same_hit-other_hit).mean(),
               uniform_regret=avg(loss[:,:,-1]).mean(),d_library=by.mean().mean(),
               lower_libraries=int(by.mean().lt(-base.TOL).sum()),
               d_backbone=diff.groupby(subset.backbone_id).mean().mean())
    if by.ngroups > 1:
        omitted = (diff.sum() - by.sum()) / (len(diff) - by.size())
        row.update(omit_min=omitted.min(),omit_max=omitted.max())
    return row


def reports(index, panels, outputs, archive, out):
    name = swap.SOURCES[index]
    details, balanced, loss, hit = outputs
    all_draws = np.ones_like(balanced)
    every = np.broadcast_to(balanced.all(axis=0),balanced.shape)
    summary = []
    for scope, eligible in (("all",all_draws),("all_draws_balanced",every),
                            ("balanced_draws_only",balanced)):
        for arm in ("same","matched"):
            row = summarize_contrast(name,scope,panels,loss,hit,eligible,arm)
            row["primary"] = scope=="all_draws_balanced" and arm=="matched"
            summary.append(row)
    detail = panels[["group_id","backbone_id","protocol_id"]].copy()
    detail["balanced_draws"] = balanced.sum(axis=0)
    replay, signs = [], []
    for j,arm in enumerate(ARMS):
        row = dict(target=name, arm=arm, sign_draws=SIGN_DRAWS)
        for metric,values in (("regret",loss),("hit",hit)):
            per_parent = values[:,:,j*WIDTH:(j+1)*WIDTH].mean(axis=0)
            detail[arm+"_"+metric] = per_parent[:,0]
            real = float(per_parent[:,0].mean())
            placebo = per_parent[:,1:].mean(axis=0)
            if arm != "matched":
                expected = float(archive.at[name, arm+"_"+metric])
                replay.append(dict(target=name,arm=arm,metric=metric,observed=real,expected=expected,
                                   match=bool(np.isclose(real,expected,rtol=0,atol=1e-7))))
            row[metric] = real
            row["uniform_"+metric] = values[:,:,-1].mean()
            row["flip_"+metric] = placebo.mean()
            row["real_minus_flip_"+metric] = real - placebo.mean()
            row["flip_"+metric+"_p05"],row["flip_"+metric+"_p95"] = np.quantile(placebo,[.05,.95])
        signs.append(row)
    detail.to_csv(out / f"{name}_overlap_parents.csv.gz",index=False)
    metrics = ["same_joint","matched_joint","other_joint","same_nearest","matched_nearest",
               "other_nearest","joint_gap_before","joint_gap_after","profile_gap_before",
               "profile_gap_after","assignment_cost"]
    grouped = details.groupby(["target","protocol_id","parents"])
    balance = grouped[metrics].mean().join(grouped[["joint_ok","profile_ok","balanced"]].sum())
    balance["draws"] = grouped.size()
    balance["all_draws_balanced"] = balance.balanced.eq(base.REPEATS)
    if not balance.draws.eq(base.REPEATS).all():
        raise ValueError("Each sublibrary needs all 20 draws")
    return summary,balance.reset_index(),replay,signs


def main(out: Path, threads: int):
    out = Path(out)
    out.mkdir(exist_ok=True,parents=True)
    if (len(swap.SOURCES)!=2 or challenge.BUDGET!=BUDGET or base.REPEATS!=20
            or base.RIDGE!=.25 or threads < 1):
        raise ValueError("B_20 requires both B_18 sources and the original design")
    ref = pd.read_csv(REFERENCE)
    archive = ref.loc[ref.method.eq("query_trace") & ref.panels.eq(BUDGET) & ref.primary.eq(True)]
    archive = archive.set_index("target",verify_integrity=True)
    if set(archive.index)!=set(swap.SOURCES) or not archive.repeats.eq(base.REPEATS).all():
        raise ValueError("Missing both frozen B_18 primary rows")
    checks, summaries, balances, negatives = [], [], [], []
    with threadpool_limits(limits=threads):
        data, old = base.frozen_inputs()
        sources = []
        for name in swap.SOURCES:
            frame = data.loc[data.source.eq(name)].reset_index(drop=True)
            panels = base.groups(frame,base.SOURCES[name])
            base.verify_cold(panels,frame.variant_y.to_numpy(float),frame[list(base.PRIORS)].to_numpy(float),old)
            sources.append((frame,panels))
        combined = pd.concat([f for f,_ in sources],ignore_index=True)
        ids = pd.concat([combined[["backbone_id",col]].rename(columns={col:"molecule"})
                         for col in ("parent_id","variant_id")])
        if ids.groupby("molecule").backbone_id.nunique().gt(1).any():
            raise ValueError("A molecule spans different backbone IDs")
        gram = base.design_matrix(combined[swap.STRUCTURE])
        n = len(sources[0][0])
        reverse = np.r_[np.arange(n,len(gram)),np.arange(n)]
        for index in range(2):
            kernel = gram if index == 0 else gram[np.ix_(reverse,reverse)]
            result = draws(index,sources[index],sources[1-index],kernel,out)
            summary,balance,replay,signs = reports(index,sources[index][1],result,archive,out)
            summaries.extend(summary)
            balances.append(balance)
            checks.extend(replay)
            negatives.extend(signs)
            del result
    checks = pd.DataFrame(checks)
    balance = pd.concat(balances,ignore_index=True)
    primary = [row for row in summaries if row["primary"]]
    checks.to_csv(out/"overlap_replay.csv",index=False)
    balance.to_csv(out/"overlap_balance.csv",index=False)
    pd.DataFrame(summaries).to_csv(out/"overlap_summary.csv",index=False)
    pd.DataFrame(negatives).to_csv(out/"overlap_signs.csv",index=False)
    passed = int(checks.match.sum())
    status = "OK" if passed==len(checks)==8 else "REVIEW"
    result = dict(status=status,replay=passed,checks=len(checks),panels=BUDGET,
                  parents=int(balance.parents.sum()),libraries=len(balance),
                  balanced_libraries=int(balance.all_draws_balanced.sum()),
                  balanced_parents=sum(int(x["parents"]) for x in primary),
                  balanced_draws=int(balance.balanced.sum()),total_draws=int(balance.draws.sum()),
                  by_target={x["target"]:dict(parents=int(x["parents"]),libraries=int(x["libraries"]),
                      d_regret=float(x["d_regret"]) if x["estimable"] else None) for x in primary})
    files = [Path(p) for p in (__file__,base.__file__,challenge.__file__,design.__file__,swap.__file__,REFERENCE)]
    meta = dict(**result,prior="none",method="query_trace",ridge=base.RIDGE,sign_draws=SIGN_DRAWS,
                seed=challenge.NEW_SEED,repeats=base.REPEATS,magnitude_weight=NORM_WEIGHT,
                joint_limit=JOINT_LIMIT,profile_limit=PROFILE_LIMIT,
                primary_scope="all_draws_balanced",primary_local_arm="matched",
                versions=[np.__version__,pd.__version__,scipy_version,rdBase.rdkitVersion],
                sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files})
    (out/"overlap_status.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(f"B_OVERLAP_{status} replay={passed}/8 balanced_libraries={result['balanced_libraries']}/"
          f"{len(balance)} balanced_parents={result['balanced_parents']}/{result['parents']}",flush=True)
    return result
