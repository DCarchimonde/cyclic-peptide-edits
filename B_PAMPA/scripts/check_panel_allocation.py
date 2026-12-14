"""Replay the standalone NumPy allocator against frozen B114e orders and scores."""
import argparse
from dataclasses import replace
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import decision_compare as dc
import design_benchmark as bench
import panel_allocation as pa
import pool_size as pool
import reliability_design as rd
import source_swap
import support_design as base

ARCHIVE = base.ROOT / "reliability_design" / "leading"
TOL = 1.e-10


def example():
    rng = np.random.default_rng(7)
    x = rng.normal(size=(11, 5))
    nh = rng.integers(0, 3, size=(11, 3))
    z = nh + 0.3*rng.normal(size=(11, 3))
    g, s = x @ x.T, z @ z.T
    pairs = np.array([[1, 6], [2, 5], [8, 7], [10, 9]])
    groups = np.array(["A", "A", "B", "C"])
    query = [[0, 4, 3]]
    all_menus = [*query, *pairs]
    inputs = g, s, nh, pairs, groups, query, all_menus
    order, a = pa.allocate(*inputs, k=2)
    model = pa.PanelAllocator(g, s, nh, all_menus)
    for k in (1, 2, 3):
        selected, coefficient = model.allocate(pairs, groups, query, k)
        if len(set(groups[selected])) != k or len(selected) != k or coefficient != a:
            raise AssertionError("Incorrect backbone constraint or changed coefficient")
        if k == 2:
            np.testing.assert_array_equal(order, selected)
    obs = np.array([.40, -.15])
    measured = pairs[order]
    scores = pa.decode(g, measured, obs, query[0])
    np.testing.assert_allclose(scores, pa.decode(g, measured[:, ::-1], -obs, query[0]), atol=TOL, rtol=0.)
    np.testing.assert_allclose(scores, pa.decode(g, measured, obs, query_cross=g[query[0]]), atol=TOL, rtol=0.)
    new = rng.normal(size=(2, x.shape[1]))
    extra = pa.decode(g, measured, obs, query_cross=new @ x.T)
    expanded = np.vstack([x, new])
    np.testing.assert_allclose(extra, pa.decode(expanded @ expanded.T, measured, obs, [11, 12]),
                               atol=TOL, rtol=0.)
    invalid = [
        lambda: pa.allocate(*inputs, k=4),
        lambda: pa.allocate(*inputs, k=0),
        lambda: model.allocate(pairs, groups, [[1, 0]], 2),
        lambda: model.allocate(pairs, groups, [[0, 0]], 2),
        lambda: pa.decode(g, measured, obs[:1], query[0]),
        lambda: pa.decode(g, measured, obs, query_cross=np.eye(2)),
        lambda: pa.decode(g, measured, obs, [-1]),
    ]
    for fn in invalid:
        try:
            fn()
        except ValueError:
            continue
        raise AssertionError("An invalid example passed validation")
    # Constant features and a zero state kernel exercise the zero-alignment fallback.
    _, zero = pa.allocate(g, np.zeros_like(s), np.zeros_like(nh), pairs, groups, query, all_menus, k=1)
    if zero != 0.:
        raise AssertionError("Degenerate geometry must yield zero weight")
    return dict(order=order.tolist(), coefficient=a, indexed_scores=scores.tolist(),
                new_scores=extra.tolist(), invalid_inputs_rejected=len(invalid))


def freeze(task, identity, reference, ledger):
    # Only the original four structural input columns remain.
    task = replace(task, frame=task.frame[source_swap.STRUCTURE].copy(), anchors={})
    features, weights = rd.local_alignment(task)
    state = 2*task.mix - task.gram
    m = task.menus
    menus = [np.arange(start, start+n) for start, n in m[["left", "size"]].itertuples(index=False, name=None)]
    planner = pa.PanelAllocator(task.gram, state, features, menus)
    a = weights["leading"]
    if abs(planner.coefficient - a) > TOL:
        raise AssertionError("Coefficient changed")
    orders = []
    for (tag, test, eligible), (r, b, matched, pool_ix, bb) in zip(
            task.layouts, rd.gate_basis(task, features), strict=True):
        np.testing.assert_array_equal(pool_ix, eligible)
        expected = eligible[rd.interpolated_order(r, b, matched, bb, a)[1]]
        pairs = np.stack([menus[j] for j in eligible])
        query = [menus[j] for j in np.flatnonzero(test)]
        order, coefficient = planner.allocate(pairs, m.backbone_id.to_numpy()[eligible], query, k=len(expected))
        actual = eligible[order]
        np.testing.assert_array_equal(actual, expected)
        bench.held._checked_orders(m, test, eligible, {"new": actual}, identity, tag)
        ledger.append(dict(**tag, coefficient=coefficient, eligible=len(eligible), parents=int(test.sum()),
                           order_digest=sha256(actual.astype("<i4").tobytes()).hexdigest()))
        orders.append(pairs[order])
    chosen = np.stack(orders)
    # The archive uses absolute menu IDs. Convert each chosen pair back to its menu.
    absolute = np.searchsorted(m.left.to_numpy(), chosen[:, :, 0])
    digest = sha256(absolute.astype("<i4").tobytes()).hexdigest()
    if digest != reference[task.name][rd.LOCAL]:
        raise AssertionError("Archived order digest changed")
    print(f"{task.name} verified {len(orders)} schedules", flush=True)
    return task, chosen, digest


def compare(task, chosen, digest, truth, old, rows):
    menus = task.menus
    sizes = menus["size"].to_numpy()
    result = np.zeros((len(menus), chosen.shape[1], 3))
    counts = np.zeros(len(menus), int)
    discrepancy, total = 0., 0
    for (_, test, _), pairs in zip(task.layouts, chosen, strict=True):
        q = np.flatnonzero(np.repeat(test, sizes))
        view = menus.loc[test].reset_index(drop=True).copy()
        view["left"] = np.cumsum(sizes[test]) - sizes[test]
        diff = truth[pairs[:, 0]] - truth[pairs[:, 1]]
        forecast = pool.forecasts(task.gram, q, pairs[None, :, 0], diff[None, :])[:, 0, :]
        scores = np.column_stack([pa.decode(task.gram, pairs[:k], diff[:k], q)
                                  for k in range(1, len(pairs)+1)])
        np.testing.assert_allclose(scores, forecast, rtol=0., atol=TOL)
        discrepancy = max(discrepancy, float(np.abs(scores-forecast).max()))
        total += scores.size
        regret, hit = base.outcomes(truth[q], scores, view)
        result[test] += np.stack((regret, hit, regret >= audit.LARGE), axis=-1)
        counts[test] += 1
    if not np.all(counts == 20):
        raise AssertionError("Unexpected query coverage")
    result /= counts[:, None, None]
    for i, cost in enumerate((*dc.GRID, 0)):
        summary = (result[:, i] if cost else result.mean(axis=1)).mean(axis=0)
        for key, value in zip(dc.ENDPOINTS, summary, strict=True):
            expected = old.loc[(task.name, cost), key]
            if abs(value-expected) > TOL:
                raise AssertionError("Archived summary changed")
            rows.append(dict(target=task.name, cost=cost, metric=key, expected=expected,
                             actual=value, error=abs(value-expected)))
    return dict(target=task.name, orders=len(chosen), digest=digest, option_scores=int(total),
                max_score_error=discrepancy)


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise ValueError("Use a fresh directory")
    status = json.loads((ARCHIVE/"status.json").read_text())
    plan = json.loads((ARCHIVE/"plan.json").read_text())
    if bench.digest(rd.__file__) != plan["code_lf"]["reliability_design.py"]:
        raise ValueError("The frozen selector changed")
    for name in ("schedules.json", "means.csv", "plan.json"):
        if bench.digest(ARCHIVE/name) != status["sha256_lf"][name]:
            raise ValueError("The frozen reference changed")
    reference = json.loads((ARCHIVE/"schedules.json").read_text())
    old = pd.read_csv(ARCHIVE/"means.csv", float_precision="round_trip")
    old = old[old.method.eq(rd.LOCAL) & old.kernel.eq("original")].set_index(["target", "cost"])
    demo = example()
    work, truth = bench.tasks()
    ledger, rows = [], []
    frozen = [freeze(task, identity, reference, ledger) for task, identity in work]
    pd.DataFrame(ledger).to_csv(out/"orders.csv", index=False, lineterminator="\n")
    details = [compare(t, c, d, y, old, rows) for (t, c, d), y in zip(frozen, truth, strict=True)]
    if len(ledger) != 200 or len(rows) != 54:
        raise AssertionError("Incomplete replay")
    pd.DataFrame(rows).to_csv(out/"metrics.csv", index=False, lineterminator="\n")
    summary = dict(status="OK", example=demo, studies=details, schedules=len(ledger),
                   scores=sum(z["option_scores"] for z in details),
                   max_score_error=max(z["max_score_error"] for z in details),
                   summary_checks=len(rows), max_summary_error=max(z["error"] for z in rows),
                   tolerance=TOL, sha256_lf={p.name:bench.digest(p) for p in
                      (Path(pa.__file__),Path(__file__),Path(rd.__file__),*sorted(out.iterdir()))})
    bench.save(out/"status.json", summary)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        main(args.out)
