"""B_19. Sequential measurements for multiple site-choice problems under a shared cap."""
import hashlib
import json
from pathlib import Path
import sys
import time
from zipfile import BadZipFile

import numpy as np
import pandas as pd
from rdkit import rdBase
from scipy import __version__ as scipy_version
from scipy.special import ndtr
from threadpoolctl import threadpool_limits

import budget_report
import query_design
import source_swap
import support_challenge as challenge
import support_design as base

CAPS = (2, 4, 8, 16, 32)   # variant measurements per target block
ACQUIRE = ("adaptive_kg", "static_kg", "adaptive_gap")
FIXED = ("query_trace", "query_nearest", "contrast_d_opt", "random")
DIRECT = ("direct_margin", "direct_random")
METHODS = ACQUIRE + FIXED + ("frozen",) + DIRECT
KEYS = [(m, cap) for m in METHODS for cap in CAPS]
COL = {key: i for i, key in enumerate(KEYS)}
NODES, WEIGHTS = np.polynomial.hermite.hermgauss(15)
NODES *= np.sqrt(2.)
WEIGHTS /= np.sqrt(np.pi)
SCENARIOS = ("single", "shared")


def digest(file):
    return hashlib.sha256(Path(file).read_bytes()).hexdigest()


def plan_key():
    return dict(code={Path(p).name: digest(p) for p in
                      [__file__, query_design.__file__, challenge.__file__, base.__file__,
                       source_swap.__file__, budget_report.__file__, base.ROOT.parent/"scripts/edit_metrics.py"]},
                archive=base.ARCHIVE, query_table=digest(source_swap.ARCHIVE), caps=list(CAPS),
                methods=list(METHODS), repeats=base.REPEATS, seed=challenge.NEW_SEED,
                ridge=base.RIDGE, shared_folds=5, nodes=len(NODES),
                versions=[sys.version, np.__version__, pd.__version__, rdBase.rdkitVersion, scipy_version])


def layout(panels, scenario):
    block, pools = challenge.assignments("sublibrary_out", panels, None)
    if scenario == "shared":
        # Balance by number of parents without using outcomes. Ties use sorted identifiers.
        counts = np.bincount(block)
        totals = np.zeros(5, dtype=int)
        allocation = np.empty(len(counts), dtype=int)
        for i in np.argsort(-counts, kind="stable"):
            k = int(totals.argmin())
            allocation[i] = k
            totals[k] += counts[i]
        if totals.min() == 0:
            raise ValueError("Need at least five whole sublibraries")
        block = allocation[block]
    return block, pools


def kg(mean, movement, left, sizes):
    """Average one-step expected gain over parent menus under a working normal model.
    Every option shares one innovation per prospective observation.
    The kernel scale supplies a ranking heuristic, not a calibrated interval.
    """
    score = np.zeros(movement.shape[1])
    two = left[sizes == 2]
    if len(two):
        gap = np.abs(mean[two] - mean[two+1])[:, None]
        sd = np.abs(movement[two] - movement[two+1])
        z = np.divide(gap, sd, out=np.zeros_like(sd), where=sd > 0)
        score += (sd*np.exp(-0.5*z*z)/np.sqrt(2*np.pi) - gap*ndtr(-z)).sum(axis=0)
    many = sizes > 2
    if many.any():
        # Symmetric 15-point Gauss-Hermite integration. At zero improvement is zero.
        lens = sizes[many]
        idx = np.flatnonzero(np.repeat(many, sizes))
        mu, delta = mean[idx], movement[idx]
        offset = np.cumsum(lens)-lens
        centered = mu - np.repeat(np.maximum.reduceat(mu, offset), lens)
        for node, weight in zip(NODES[8:], WEIGHTS[8:]):
            step = delta*node
            plus = np.maximum.reduceat(centered[:, None]+step, offset, axis=0)
            minus = np.maximum.reduceat(centered[:, None]-step, offset, axis=0)
            score += weight*(plus+minus).sum(axis=0)
    return np.maximum(score / len(left), 0.)


def score_gap(mean, movement, left, sizes):
    # Adaptive comparator: prioritize variance reduction at close predicted decisions.
    value = np.zeros(movement.shape[1])
    for size in np.unique(sizes):
        starts = left[sizes == size]
        indices = starts[:, None] + np.arange(size)
        rank = np.argsort(-mean[indices], axis=1, kind="stable")[:, :2]
        first, second = np.take_along_axis(indices, rank, axis=1).T
        weight = 1 / (1 + (mean[first] - mean[second])**2 / base.RIDGE)
        value += weight @ (movement[first] - movement[second])**2
    return value / len(left)


def acquire(method, prior, q, left, sizes, candidate, cov, cross, fallback, observe):
    """Only observe(j) may fetch a support label, after j is committed."""
    remaining = cov.copy()
    d = cross.copy()
    mean = prior[q].copy()
    fitted = prior[candidate] - prior[candidate+1]
    order, decisions, tie_count = [], {}, 0
    for step in range(challenge.BUDGET):
        noise = base.RIDGE + np.diag(remaining)
        if not np.isfinite(noise).all() or noise.min() <= 0:
            raise ArithmeticError("Degenerate posterior update")
        move = d / np.sqrt(noise)
        gain = (score_gap if method == "adaptive_gap" else kg)(mean, move, left, sizes)
        if not np.isfinite(gain).all():
            raise ArithmeticError("Nonfinite acquisition score")
        j, tie = query_design.choose_index(gain, order, fallback)
        j = int(j)
        order.append(j)
        tie_count += int(tie)
        col = remaining[:, j].copy()
        target_col = d[:, j].copy()
        if method != "static_kg":
            error = (observe(j) - fitted[j]) / noise[j]
            mean += target_col * error
            fitted += col * error
            if 2*len(order) in CAPS:
                decisions[2*len(order)] = mean.copy()
        # Static KG updates covariance but fixes all choices before seeing labels.
        d -= np.outer(target_col, col) / noise[j]
        remaining -= np.outer(col, col) / noise[j]
    return order, decisions, tie_count


def direct_orders(prior, left, sizes, rng):
    margins = np.empty(len(left))
    for i, (lo, n) in enumerate(zip(left, sizes)):
        values = np.sort(prior[lo:lo+n])
        margins[i] = values[-1] - values[-2]
    return {"direct_margin": np.lexsort((rng.random(len(left)), margins)),
            "direct_random": rng.permutation(len(left))}


def buy(order, sizes, cap):
    # No partial menus. Repack separately at each cap, skipping menus that no longer fit.
    chosen, spent = [], 0
    for k in order:
        if spent + sizes[k] <= cap:
            spent += int(sizes[k])
            chosen.append(k)
        if spent == cap:
            break
    return np.asarray(chosen, dtype=int), spent


def run_draw(index, scenario, rep, panels, block, pools, gram, prior, y):
    rng = np.random.default_rng([challenge.NEW_SEED, index, rep] + ([19] if scenario == "shared" else []))
    pred = np.full((len(y), len(KEYS)), np.nan)
    spent = np.zeros((len(np.unique(block)), len(KEYS)), dtype=int)
    revealed = np.zeros((len(block), len(KEYS)), dtype=bool)
    backbones = panels.backbone_id.to_numpy()
    protocols = panels.protocol_id.to_numpy()
    names = panels.group_id.to_numpy()
    sizes = panels["size"].to_numpy()
    starts = panels.left.to_numpy()
    site_blocks = np.repeat(block, sizes)
    evidence = []
    for fold in np.unique(block):
        held = block == fold
        h = np.flatnonzero(held)
        q = np.flatnonzero(site_blocks == fold)
        count = sizes[held]
        local = np.cumsum(count)-count
        banned = set(backbones[held])
        order = source_swap.order_pool(pools, banned, rng)
        if (len(order) < challenge.BUDGET or set(backbones[order]) & banned
                or len(set(backbones[order])) != len(order) or set(protocols[order]) & set(protocols[held])
                or not np.all(sizes[order] == 2)):
            raise ValueError(f"Invalid or insufficient donor pool in {scenario} block {fold}: {len(order)}")
        candidate = starts[order]
        u, v, weights = query_design.query_contrasts(panels, held)
        fixed, cov, _, _ = source_swap.select(gram, candidate, u, v, weights)
        cross = gram[np.ix_(q, candidate)] - gram[np.ix_(q, candidate+1)]
        for method in ACQUIRE + FIXED:
            checked, ties = {}, 0
            if method in ACQUIRE:
                seen = []
                def observe(j):
                    if j in seen:
                        raise ValueError("Duplicate purchase")
                    seen.append(j)
                    pos = candidate[j]
                    return y[pos] - y[pos+1]
                plan, checked, ties = acquire(method, prior, q, local, count, candidate, cov,
                                               cross, fixed["contrast_d_opt"], observe)
                if seen != ([] if method == "static_kg" else plan):
                    raise ValueError("Incorrect observation order")
            else:
                plan = fixed[method]
            if len(plan) != challenge.BUDGET or len(set(plan)) != len(plan):
                raise ValueError("Incorrect donor budget")
            used = candidate[plan]
            for cap in CAPS:
                j = COL[method, cap]
                solution = source_swap.predict(gram, prior[:, None], q, used[:cap//2], y)[:, 0]
                if cap in checked and not np.allclose(checked[cap], solution, atol=1e-7, rtol=0):
                    raise ArithmeticError("Online update disagrees with exact ridge solve")
                pred[q, j] = solution
                spent[fold, j] = cap
            evidence.append(dict(block=int(fold), method=method, pool=len(candidate), fallbacks=ties,
                                 ordered_groups=names[order[plan]].tolist()))
        for cap in CAPS:
            pred[q, COL["frozen", cap]] = prior[q]
        direct_rng = np.random.default_rng([challenge.NEW_SEED, 190, index, rep,
                                            int(fold), int(scenario=="shared")])
        for method, sequence in direct_orders(prior[q], local, count, direct_rng).items():
            for cap in CAPS:
                j = COL[method, cap]
                chosen, cost = buy(sequence, count, cap)
                measured = h[chosen]
                revealed[measured, j] = True
                spent[fold, j] = cost
                pred[q, j] = prior[q]
                take = q[np.repeat(revealed[h, j], count)]
                if len(take) != cost or cost > cap:
                    raise ValueError("Bad direct measurement accounting")
                pred[take, j] = y[take]
                evidence.append(dict(block=int(fold), method=method, budget=cap, spent=cost,
                                     ordered_groups=names[measured].tolist()))
    loss, hit = base.outcomes(y, pred, panels)
    if (np.abs(loss[revealed]) > base.TOL).any() or (hit[revealed] < 1-base.TOL).any():
        raise ValueError("Measured full menu should recover its own optimum")
    return dict(loss=loss, hit=hit, measured=revealed, spent=spent, audit=np.asarray(json.dumps(evidence)))


def checkpoint(path, args):
    if path.is_file():
        try:
            with np.load(path, allow_pickle=False) as z:
                return {k:z[k] for k in ("loss", "hit", "measured", "spent", "audit")}
        except (OSError, ValueError, KeyError, BadZipFile, EOFError):
            pass
    data = run_draw(*args)
    tmp = path.with_suffix(".tmp")
    with tmp.open("wb") as f:
        np.savez_compressed(f, **data)
    tmp.replace(path)
    return data


def series(index, name, frame, archived, cache, out):
    panels = base.groups(frame, base.SOURCES[name])
    y = frame.variant_y.to_numpy(float)
    all_prior = frame[list(base.PRIORS)].to_numpy(float)
    base.verify_cold(panels, y, all_prior, archived)
    gram = base.design_matrix(frame[source_swap.STRUCTURE])
    if not np.isfinite(gram).all() or not np.allclose(gram, gram.T):
        raise ValueError("Invalid structural matrix")
    prior = all_prior[:, 1]
    parents, costs, replays = [], [], []
    ref = pd.read_csv(source_swap.ARCHIVE)
    ref = ref.loc[ref.source.eq(name)].set_index("comparator", verify_integrity=True)
    for scenario in SCENARIOS:
        block, pools = layout(panels, scenario)
        nblock = len(np.unique(block))
        sums = {}
        t0 = time.monotonic()
        dest = out / f"{name}_{scenario}_orders.jsonl"
        with dest.open("w",encoding="utf-8") as stream:
            for rep in range(base.REPEATS):
                file = cache / f"{name}_{scenario}_{rep:02d}.npz"
                data = checkpoint(file, (index,scenario,rep,panels,block,pools,gram,prior,y))
                for label in ("loss","hit","measured","spent"):
                    x = data[label]
                    expected_shape = (nblock if label=="spent" else len(panels), len(KEYS))
                    if x.shape != expected_shape or not np.isfinite(x).all():
                        raise ValueError(f"Damaged checkpoint: {file}")
                    if label not in sums:
                        sums[label] = np.zeros_like(x, dtype=float)
                    sums[label] += x
                stream.write(json.dumps(dict(repeat=rep, choices=json.loads(str(data["audit"]))))+"\n")
                print(f"B_19 {name} {scenario} {rep+1}/{base.REPEATS} elapsed={time.monotonic()-t0:.0f}s",flush=True)
        values = {key:t/base.REPEATS for key,t in sums.items()}
        core = panels[["protocol_id","backbone_id","group_id"]].copy()
        core = core.assign(target=name,scenario=scenario,block=block,options=panels["size"])
        bill = core.groupby("block", as_index=False).agg(sites=("options","sum"), n_parents=("options","size"))
        for j, (method, cap) in enumerate(KEYS):
            parents.append(core.assign(method=method,budget=cap,regret=values["loss"][:,j],
                                       hit=values["hit"][:,j],measured=values["measured"][:,j]))
            costs.append(bill.assign(target=name,scenario=scenario,method=method,budget=cap,
                                     spent=values["spent"][:,j]))
            if scenario=="single" and cap==32 and method in FIXED:
                row = ref.loc[method if method!="query_trace" else "random"]
                for metric, key in [("regret","loss"),("hit","hit")]:
                    expected = float(row[("query_" if method=="query_trace" else "control_")+metric])
                    actual = float(values[key][:,j].mean())
                    replays.append(dict(target=name,method=method,metric=metric,expected=expected,
                                        observed=actual,match=bool(np.isclose(actual,expected,atol=1e-7,rtol=0))))
    return pd.concat(parents,ignore_index=True), pd.concat(costs,ignore_index=True), replays


def evaluate(out, cache, threads):
    all_parents, all_costs, replays = [], [], []
    with threadpool_limits(limits=threads):
        data, archive = base.frozen_inputs()
        for idx, name in enumerate(base.SOURCES):
            frame = data.loc[data.source.eq(name)].reset_index(drop=True)
            p, c, r = series(idx, name, frame, archive, cache, out)
            all_parents.append(p)
            all_costs.append(c)
            replays.extend(r)
    parents, spend = pd.concat(all_parents,ignore_index=True), pd.concat(all_costs,ignore_index=True)
    parents.to_csv(out/"budget_parents.csv.gz", index=False)
    spend.to_csv(out/"spend.csv", index=False)
    replay = pd.DataFrame(replays)
    replay.to_csv(out/"budget_replay.csv",index=False)
    stats = budget_report.write_report(out, parents, spend)
    # Decompose the effect of calibration. Each row represents the same parents
    # as its frozen reference, including fractional hits under exact ties.
    keys = ["target","scenario","budget","group_id"]
    frozen = parents.loc[parents.method.eq("frozen"), keys+["hit","regret"]].rename(
        columns={"hit":"cold_hit","regret":"cold_loss"})
    paired = parents.merge(frozen,on=keys,validate="many_to_one")
    delta = paired.cold_loss - paired.regret
    net_hit = paired.hit - paired.cold_hit
    paired = paired.assign(gain=delta.clip(lower=0), harm=(-delta).clip(lower=0),
                           improved=delta.gt(base.TOL), worsened=delta.lt(-base.TOL),
                           hit_gain=net_hit.clip(lower=0),hit_loss=(-net_hit).clip(lower=0))
    effects = paired.groupby(["target","scenario","budget","method"]).agg(
        parents=("group_id","size"),improved=("improved","sum"),worsened=("worsened","sum"),
        mean_saved=("gain","mean"),mean_added=("harm","mean"),
        hit_mass_gained=("hit_gain","sum"),hit_mass_lost=("hit_loss","sum"))
    effects.to_csv(out/"rescue_harm.csv")
    stats.update(replay=int(replay.match.sum()),checks=len(replay),parents=sum(base.SOURCES.values()))
    return stats

