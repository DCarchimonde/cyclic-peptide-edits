"""B48. How large a change in purchased values can the winning site tolerate?

Fix the prior, the eight Trace pairs and the kernel. The score difference for
any two sites is affine in the eight measured contrasts. An error bounded by
e on each of 16 distinct variants permits every contrast to vary independently
by up to 2e. For one query, the first competitor to reach the top tie set
therefore gives the exact radius of strict winner stability.
"""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import heldout_design as study
import paired_priors as design
import source_swap
import support_challenge as controls
import support_design as base

ARCHIVE = "b2fcb53a13b7b89bd374aff2e708659456e3b2d007f0788034649f88a502e41b"
POLICY, BUDGET = "query_trace_binary", 16
PRIORS = ("no_prior", "chem_site", "CycDelta_matched_refit")
RADII = (0., .01, .025, .05, .10, .20)
METRICS = ("regret", "hit", "large_loss")


def reference():
    path = base.ROOT / "reference_review/prior_effects.csv"
    lf = path.read_bytes().replace(b"\r\n", b"\n")
    if ARCHIVE not in {hashlib.sha256(x).hexdigest() for x in (lf, lf.replace(b"\n", b"\r\n"))}:
        raise ValueError("Restore B43 prior_effects.csv in results/reference_review")
    if (design.PRIMARY != (POLICY, BUDGET) or study.NBUY != 8 or base.RIDGE != .25
            or base.TOL != 1.e-7 or study.REPS != tuple(range(1, 21))):
        raise ValueError("Changed design or tie rule")
    frame = pd.read_csv(path, float_precision="round_trip")
    refs = frame.loc[frame.policy.eq(POLICY) & frame.budget.eq(BUDGET) & frame.prior.isin(PRIORS)
                     & frame.contrast.eq("update_minus_cold")]
    if len(refs) != 6 or not refs.primary.eq(True).all() or refs.chem_site_informed.any():
        raise ValueError("Expected six primary summaries for the selected priors")
    return refs.set_index(["target", "prior"], verify_integrity=True)


def affine(gram, prior, q, left, observed):
    right = left + 1
    paid = np.r_[left, right]
    if (len(left) != 8 or len(set(paid)) != BUDGET or np.intersect1d(q, paid).size
            or not np.isfinite(observed).all()):
        raise ValueError("Invalid or overlapping purchase")
    cross = gram[:, left] - gram[:, right]
    system = cross[left] - cross[right] + base.RIDGE * np.eye(len(left))
    weights = np.linalg.solve(system.T, cross[q].T).T
    residuals = observed[:, None] - (prior[left] - prior[right])
    pred = base.adjust(gram, prior, q, left, right, observed)
    reconstructed = prior[q] + weights @ residuals
    # Replay each response column against the actual updater under a change
    # to just one purchased contrast. No query labels enter these checks.
    errors = [np.max(np.abs(reconstructed - pred))]
    for delta in .1 * np.eye(len(left)):
        new = base.adjust(gram, prior, q, left, right, observed + delta)
        errors.append(np.max(np.abs(new - pred - (weights @ delta)[:, None])))
    if not np.isfinite(errors).all() or max(errors) > 1.e-10:
        raise ValueError("Linear response reconstruction failed")
    return pred, weights, float(max(errors))


def radii(view, pred, weights):
    sizes = view["size"].to_numpy()
    starts = view.left.to_numpy()
    owner = np.repeat(np.arange(len(view)), sizes)
    rows = np.arange(len(pred))[:, None]
    high = np.maximum.reduceat(pred, starts, axis=0)
    # Pick one actual maximum solely to express the gaps. A second site
    # within the tie tolerance makes the reported radius zero.
    first = np.minimum.reduceat(np.where(pred == high[owner], rows, len(pred)), starts, axis=0)
    best = first[owner]
    gap = high[owner] - pred
    slope = 2. * np.abs(weights[best] - weights[:, None, :]).sum(axis=2)
    reach = np.full_like(pred, np.inf)
    np.divide(gap - base.TOL, slope, where=slope > 0, out=reach)
    reach[gap <= base.TOL] = 0.
    reach[best == rows] = np.inf
    radius = np.minimum.reduceat(reach, starts, axis=0)
    tied = np.add.reduceat((gap <= base.TOL).astype(int), starts, axis=0) > 1
    if (np.isnan(radius).any() or np.any(radius < 0)
            or not np.array_equal(tied, radius == 0)):
        raise ValueError("Inconsistent winner or tie radius")
    return radius


def evaluate(source, menus, orders, gram, prior, y):
    shape = (len(study.REPS), len(menus), len(PRIORS))
    radius, regret, hit = (np.full(shape, np.nan) for _ in range(3))
    error = 0.
    sizes = menus["size"].to_numpy()
    for i, (tag, test, choices) in enumerate(orders, 1):
        rep = tag["rep"] - 1
        if not np.isnan(radius[rep, test]).all():
            raise ValueError("Repeated query in layout")
        view = menus.loc[test].reset_index(drop=True).copy()
        view["left"] = np.cumsum(sizes[test]) - sizes[test]
        q = np.flatnonzero(np.repeat(test, sizes))
        left = menus.left.to_numpy()[choices[POLICY]]
        pred, weights, err = affine(gram, prior, q, left, y[left] - y[left + 1])
        error = max(error, err)
        radius[rep, test] = radii(view, pred, weights)
        regret[rep, test], hit[rep, test] = base.outcomes(y[q], pred, view)
        if i % 25 == 0:
            print(f"B48 {source} {i}/{len(orders)} folds", flush=True)
    if np.isnan(radius).any() or not np.isfinite(regret).all() or not np.isfinite(hit).all():
        raise ValueError("Missing query or nonfinite metric")
    return radius, regret, hit, error


def curve(tag, eps, radius, regret, hit):
    stable = radius > eps
    row = dict(**tag, per_variant_radius=eps, decisions=stable.size, stable=int(stable.sum()),
               stable_fraction=stable.mean(), tied_fraction=(radius == 0).mean(),
               infinite_radius_fraction=np.isposinf(radius).mean(),
               nominal_regret=regret.mean(), nominal_hit=hit.mean())
    for name, mask in (("stable", stable), ("fragile", ~stable)):
        row[name + "_nominal_regret"] = regret[mask].mean() if mask.any() else None
        row[name + "_nominal_hit"] = hit[mask].mean() if mask.any() else None
    return row


def main(out: Path, threads: int):
    ref = reference()
    data, archived = base.frozen_inputs()
    reports, layouts, replay, local = [], [], [], []
    worst_error = 0.
    with threadpool_limits(limits=threads):
        for idx, source in enumerate(base.SOURCES):
            frame = data.loc[data.source.eq(source)].reset_index(drop=True)
            menus = base.groups(frame, base.SOURCES[source])
            ids = study.identities(frame, menus)
            gram = base.design_matrix(frame[source_swap.STRUCTURE])
            prior = frame[list(PRIORS)].to_numpy(float)
            sim = controls.parent_similarity(frame, menus)
            orders, _ = design.schedules(idx, source, menus, ids, gram, prior[:, 1], sim)
            y = frame.variant_y.to_numpy(float)
            base.verify_cold(menus, y, frame[list(base.PRIORS)].to_numpy(float), archived)
            radius, regret, hit, error = evaluate(source, menus, orders, gram, prior, y)
            worst_error = max(worst_error, error)
            for k, name in enumerate(PRIORS):
                tag = dict(target=source, prior=name, policy=POLICY, budget=BUDGET,
                           primary_prior=(k == 0), parents=len(menus))
                old = ref.loc[(source, name)]
                if old.parents != len(menus) or old.layouts != len(study.REPS):
                    raise ValueError("Changed B43 population")
                r, loss, hits = radius[:, :, k], regret[:, :, k], hit[:, :, k]
                for metric, values in zip(METRICS, (loss, hits, loss >= audit.LARGE), strict=True):
                    expected = old["update_" + metric]
                    observed = values.mean(axis=0).mean()
                    replay.append(dict(**tag, metric=metric, observed=observed, expected=expected,
                                       match=bool(np.isclose(observed, expected, atol=base.TOL, rtol=0))))
                for eps in RADII:
                    reports.append(curve(dict(**tag, layouts=len(study.REPS)), eps, r, loss, hits))
                for j, rep in enumerate(study.REPS):
                    local.append(menus[study.KEYS].assign(target=source, rep=rep, prior=name,
                                 radius=r[j], nominal_regret=loss[j], nominal_hit=hits[j]))
                    for eps in RADII:
                        layouts.append(curve(dict(**tag, rep=rep), eps, r[j], loss[j], hits[j]))
            del gram, sim
    ledger = "sensitivity_parents_local.csv.gz"
    pd.concat(local, ignore_index=True).to_csv(out/ledger, index=False, compression="gzip")
    pd.DataFrame(reports).to_csv(out/"sensitivity_curves.csv", index=False)
    pd.DataFrame(layouts).to_csv(out/"sensitivity_layouts.csv", index=False)
    pd.DataFrame(replay).to_csv(out/"sensitivity_replay.csv", index=False)
    n = sum(int(r["match"]) for r in replay)
    ok = n == len(replay) == 18 and len(reports) == 36 and len(layouts) == 720
    info = dict(status="OK" if ok else "REVIEW", replay=n, checks=len(replay),
                folds=200, primary_prior=PRIORS[0], priors=list(PRIORS), policy=POLICY,
                budget=BUDGET, radii=list(RADII), max_affine_error=worst_error)
    split.write(out/"sensitivity_status.json", dict(**info,
        archive_sha256=ARCHIVE, local_sha256={ledger:split.sha(out/ledger)}, tie_tolerance=base.TOL,
        radius="Smallest per-value absolute perturbation allowing another site into the top tie set. "
               "Each rival needs (gap - tolerance) / (2 times the L1 norm of the weight difference). "
               "Take the minimum. A nominal tie has radius zero. A unique winner with invariant gaps has infinite radius.",
        reporting="Stable iff radius strictly exceeds the hypothetical bound in log10 permeability units. "
                  "Aggregate over equal-size layouts with each parent represented once per layout. "
                  "Subgroup means pool nominal decisions within the indicated stratum. Empty strata are blank.",
        scope="Fixed purchases, priors, kernel, structures and query outcomes. The bounds are hypothetical. "
              "Assay noise is unknown. Each parent can have a different worst perturbation. "
              "Fragile decisions need not change jointly. Stability does not imply accuracy."))
    print("B_SENSITIVITY_{status} replay={replay}/{checks} folds={folds}".format(**info), flush=True)
    return info
