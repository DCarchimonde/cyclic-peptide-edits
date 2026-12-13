"""B43. Cross four frozen priors with the same calibration purchases.

Within each held-out fold and design, all four predictors receive the same
ordered pairs. The cold counterpart uses no measurements. Query outcomes
enter scoring only after the predictions have been fixed.
"""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import heldout_design as study
import source_swap
import support_challenge as controls
import support_design as base

ARCHIVE = "3dff6ab9655272cf5172250622c218b906078a7f2d1b52462cff6dce04cc646b"
PRIORS = ("no_prior", "chem_site", "explicit_edit", "CycDelta_matched_refit")
POLICIES = ("query_trace_binary", "query_nearest_binary", "cover_gap_binary")
PRIMARY = ("query_trace_binary", 16)
METRICS = ("regret", "hit", "large_loss")
SEED = 2026121343
TOL = 1.e-7


def reference():
    path = base.ROOT / "switch_review/switch_summary.csv"
    lf = path.read_bytes().replace(b"\r\n", b"\n")
    if ARCHIVE not in {hashlib.sha256(b).hexdigest() for b in (lf, lf.replace(b"\n", b"\r\n"))}:
        raise ValueError("Restore the B36 archive in results/switch_review")
    if (tuple(base.PRIORS) != PRIORS or tuple(study.BUDGETS) != (4, 8, 16)
            or tuple(study.REPS) != tuple(range(1, 21)) or tuple(audit.COLS) != METRICS):
        raise ValueError("Expected frozen priors, budgets, layouts and endpoints")
    return pd.read_csv(path).set_index(["target", "policy", "budget"], verify_integrity=True)


def schedules(idx, source, menus, identity, gram, chem_site, similarity):
    # Trace and nearest depend only on structure. Coverage uses the original
    # chem_site ordering and gaps, even for the zero-prior scoring arm.
    frozen, bills = [], []
    for tag, test, pool in study.layouts(idx, source, menus, identity, []):
        rng = np.random.default_rng([split.SEED, idx, tag["rep"], tag["block"], 28])
        plans = study.plans(menus, test, pool, gram, chem_site, similarity, rng)
        chosen = {name: plans[name] for name in POLICIES}
        bills.extend(study._checked_orders(menus, test, pool, chosen, identity, tag))
        frozen.append((tag, test, chosen))
    if len(frozen) != 100 or len(bills) != 100 * len(POLICIES) * 8:
        raise ValueError("Incomplete B36 purchases")
    return frozen, bills


def forecasts(menus, test, orders, gram, priors, observe):
    view = menus.loc[test].reset_index(drop=True).copy()
    sizes = view["size"].to_numpy()
    view["left"] = np.cumsum(sizes) - sizes
    q = np.flatnonzero(np.repeat(test, menus["size"].to_numpy()))
    starts = menus.left.to_numpy()
    pred = [priors[q]]
    for name in POLICIES:
        left = starts[orders[name]]
        for budget in study.BUDGETS:
            a = left[:budget // 2]
            b = a + 1
            # One observed vector and one kernel solve with four RHS columns.
            paired = observe(a, b)
            pred.append(base.adjust(gram, priors, q, a, b, paired))
    return view, q, np.concatenate(pred, axis=1)


def score(source, menus, frozen, gram, priors, y):
    # Axes are layout, parent, purchase arm, prior and endpoint. Store each
    # cold result once even though it is the comparator in all nine designs.
    arms = 1 + len(POLICIES) * len(study.BUDGETS)
    values = np.full((len(study.REPS), len(menus), arms, len(PRIORS), len(METRICS)), np.nan)
    seen = np.zeros(values.shape[:2], dtype=bool)
    for i, (tag, test, orders) in enumerate(frozen, 1):
        rep = tag["rep"] - 1
        if seen[rep, test].any():
            raise ValueError("A parent occurs in two test folds")
        view, q, pred = forecasts(menus, test, orders, gram, priors, lambda a, b: y[a] - y[b])
        loss, hit = base.outcomes(y[q], pred, view)
        metrics = np.stack((loss, hit, loss >= audit.LARGE), axis=-1)
        values[rep, test] = metrics.reshape(len(view), arms, len(PRIORS), len(METRICS))
        seen[rep, test] = True
        if i % 25 == 0:
            print(f"B43 {source} {i}/{len(frozen)} folds", flush=True)
    if (not seen.all() or not np.isfinite(values).all()
            or not np.allclose(values[:, :, 0], values[0, :, 0], atol=TOL, rtol=0)):
        raise ValueError("Missing predictions or inconsistent cold arm")
    return values


def contrasts(cold, revised, k):
    delta = revised[:, :, k] - cold[:, :, k]
    yield "update_minus_cold", delta
    if k:
        yield "update_minus_no_prior", revised[:, :, k] - revised[:, :, 0]
        yield "difference_in_updates", delta - (revised[:, :, 0] - cold[:, :, 0])


def summarize(idx, source, menus, values, ref, reports, clusters, replay, local):
    labels = menus[["protocol_id", "backbone_id"]].reset_index(drop=True)
    weights = {}
    for j, key in enumerate(labels):
        n = labels[key].nunique()
        rng = np.random.default_rng([SEED, idx, j])
        weights[key] = rng.multinomial(n, np.full(n, 1. / n), size=audit.DRAWS).astype(float)
    cold = values[:, :, 0]
    avg = values.mean(axis=0)
    arms = [(policy, budget) for policy in POLICIES for budget in study.BUDGETS]
    for a, (policy, budget) in enumerate(arms, 1):
        revised = values[:, :, a]
        tag = dict(target=source, policy=policy, budget=budget, chem_site_informed=policy=="cover_gap_binary")
        old = ref.loc[(source, policy, budget)]
        if old.parents != len(menus):
            raise ValueError("Changed B36 parent count")
        for arm, slot in (("cold", 0), ("full", a)):
            for metric, observed in zip(METRICS, avg[:, slot, 1].mean(axis=0), strict=True):
                expected = old[arm + "_" + metric]
                replay.append(dict(**tag, arm=arm, metric=metric, observed=observed, expected=expected,
                                   match=bool(np.isclose(observed, expected, atol=TOL, rtol=0))))
        for k, prior in enumerate(PRIORS):
            part = menus[study.KEYS].assign(**tag, prior=prior)
            summary = {}
            for label, slot, p in (("cold", 0, k), ("update", a, k), ("no_prior_cold", 0, 0),
                                   ("no_prior_update", a, 0)):
                for j, metric in enumerate(METRICS):
                    key = label + "_" + metric
                    summary[key] = avg[:, slot, p, j].mean()
                    if label in ("cold", "update"):
                        part[key] = avg[:, slot, p, j]
            local.append(part)
            for contrast, delta in contrasts(cold, revised, k):
                primary = (policy, budget) == PRIMARY and contrast == "update_minus_cold"
                ident = dict(**tag, prior=prior, contrast=contrast, primary=primary)
                d = pd.DataFrame(delta.mean(axis=0), columns=METRICS)
                reports.append(dict(**ident, **summary, parents=len(d), layouts=len(delta),
                                    delta_regret=d.regret.mean(), delta_hit=d.hit.mean(),
                                    delta_large_loss=d.large_loss.mean(),
                                    lower_layouts=int((delta[:, :, 0].mean(axis=1) < -TOL).sum()),
                                    lower_parents=int(d.regret.lt(-TOL).sum()),
                                    higher_parents=int(d.regret.gt(TOL).sum())))
                for key, draws in weights.items():
                    audit.summarize(d, labels[key], draws, dict(**ident, cluster=key), clusters)


def main(out: Path, threads: int):
    ref = reference()
    data, archived = base.frozen_inputs()
    reports, clusters, replay, local, bills = [], [], [], [], []
    with threadpool_limits(limits=threads):
        for idx, source in enumerate(base.SOURCES):
            frame = data.loc[data.source.eq(source)].reset_index(drop=True)
            menus = base.groups(frame, base.SOURCES[source])
            identity = study.identities(frame, menus)
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            priors = frame[list(PRIORS)].to_numpy(float)
            similarity = controls.parent_similarity(frame, menus)
            frozen, paid = schedules(idx, source, menus, identity, gram, priors[:, 1], similarity)
            bills.extend(paid)
            y = frame.variant_y.to_numpy(float)
            base.verify_cold(menus, y, priors, archived)
            values = score(source, menus, frozen, gram, priors, y)
            summarize(idx, source, menus, values, ref, reports, clusters, replay, local)
            del values, gram, similarity
    ledger, orders = "prior_parents_local.csv.gz", "prior_purchases_local.csv.gz"
    pd.concat(local, ignore_index=True).to_csv(out/ledger, index=False, compression="gzip")
    pd.DataFrame(bills).to_csv(out/orders, index=False, compression="gzip")
    summary = pd.DataFrame(reports)
    summary.to_csv(out/"prior_effects.csv", index=False)
    pd.DataFrame(clusters).to_csv(out/"prior_clusters.csv", index=False)
    pd.DataFrame(replay).to_csv(out/"prior_replay.csv", index=False)
    checks = sum(int(r["match"]) for r in replay)
    primary = summary.loc[summary.primary]
    ok = (checks == len(replay) == 108 and len(summary) == 180 and len(clusters) == 1080
          and len(primary) == 8 and len(bills) == 4800)
    info = dict(status="OK" if ok else "REVIEW", replay=checks, checks=len(replay),
                folds=200, primary_policy=PRIMARY[0], primary_budget=PRIMARY[1],
                contrasts=len(summary), primary_rows=len(primary), priors=list(PRIORS),
                lower_by_prior={p:int(primary.loc[primary.prior.eq(p),"delta_regret"].lt(-TOL).sum())
                                for p in PRIORS} if ok else None)
    split.write(out/"prior_status.json", dict(**info, seed=SEED, draws=audit.DRAWS,
        archive_sha256=ARCHIVE, local_sha256={n:split.sha(out/n) for n in (ledger, orders)},
        definitions={
            "update_minus_cold":"Updated score minus its own cold comparator. Primary on Trace at 16.",
            "update_minus_no_prior":"Updated score minus the zero-prior update on identical pairs.",
            "difference_in_updates":"Change from cold minus the corresponding change from zero prior."},
        direction="Negative favors first arm for regret and large loss. Positive favors first arm for hit.",
        coverage="Coverage uses chem_site for acquisition for all arms. Trace and nearest use structure alone.",
        zero="Without a prior or measurements the tie rule averages over all available sites.",
        limits="Conditional cluster reweighting after averaging repeated layouts within parent. Same two "
               "studies and frozen plans. No simultaneous inference across priors, designs or budgets."))
    print("B_PRIORS_{status} replay={replay}/{checks} primary={primary_rows}".format(**info), flush=True)
    return info
