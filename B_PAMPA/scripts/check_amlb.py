"""Independent arithmetic, input provenance, and leakage checks on the AMLB replay."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from amlb_transfer import MAX_BUDGET, RIDGE, TOL, evaluate, load_amlb, read_records


def logdet_dopt(d):
    """Slow direct log determinants as a cross-check on the Schur implementation."""
    ids = np.flatnonzero(d["reference_mask"])
    a, b = d["pairs"][ids].T
    X = np.eye(len(d["K"]))[a] - np.eye(len(d["K"]))[b]
    R = X @ d["K"] @ X.T + RIDGE * np.eye(len(ids))

    def utility(seq):
        sign, logdet = np.linalg.slogdet(R[np.ix_(seq, seq)])
        assert sign == 1
        return logdet

    chosen = []
    for _ in range(MAX_BUDGET):
        candidates = [i for i in ids if i not in chosen]
        util = np.array([utility(chosen + [i]) for i in candidates])
        # Several design pivots reach machine precision ties. Verify a maximizing prefix.
        i = d["greedy"][len(chosen)]
        assert i in candidates
        assert util.max() - util[candidates.index(i)] < 1e-10
        chosen.append(i)
    for slot in range(MAX_BUDGET):
        candidates = [i for i in ids if i not in chosen or chosen[slot] == i]
        def nested(i):
            sequence = chosen[:slot] + [i] + chosen[slot+1:]
            return sum(utility(sequence[:k+1]) for k in range(slot, MAX_BUDGET))
        best = max(candidates, key=nested)
        if nested(best) > nested(chosen[slot]) + 1.e-10:
            chosen[slot] = best
    np.testing.assert_array_equal(d["exchange"], chosen)
    print("PASS D-opt prefix maximizers and exchange sweep with direct log determinants")


def check(cache, out):
    d = load_amlb(cache)
    reverse = load_amlb(cache, reverse=True)
    assert d["K"].shape == (142, 142)
    np.testing.assert_array_equal(d["pairs"].ravel(), np.arange(142))
    assert len(np.unique(d["did"])) == 71 and d["reference_mask"].sum() == 36
    ref = d["reference_mask"]
    assert set(d["uploader"][ref]).isdisjoint(d["uploader"][~ref])
    np.testing.assert_allclose(d["z"][ref].mean(axis=0), np.zeros(5), atol=1.e-12)
    np.testing.assert_allclose(d["z"][ref].std(axis=0), np.ones(5), atol=1.e-12)
    for key in ("K", "S"):
        np.testing.assert_allclose(d[key], d[key].T)
        assert np.linalg.eigvalsh(d[key]).min() > -1.e-10
        np.testing.assert_allclose(np.diag(d[key]), np.ones(142))
    print("PASS dataset and uploader separation, metadata scaling, kernel symmetry and spectrum")
    for key in ("y", "seconds"):
        np.testing.assert_array_equal(d[key], reverse[key + "_eval"])
        np.testing.assert_array_equal(reverse[key], d[key + "_eval"])
    m, raw = read_records(cache, "2021Q3")
    indexes = {"AutoGluon_benchmark": 0, "autosklearn2": 1}
    for framework, index in indexes.items():
        f = raw[raw.framework == framework]
        for start, suffix in ((0, ""), (5, "_eval")):
            g = f[f.fold.between(start, start + 4)].groupby("id")
            assert (g.size() == 5).all() and len(g) == len(m)
            np.testing.assert_allclose(g.acc.mean().loc[m.id], d["y"+suffix][index::2])
            np.testing.assert_allclose(g.duration.sum().loc[m.id], d["seconds"+suffix][index::2])
    print("PASS forward/reverse acquisition and scoring indices, raw averages and summed durations")
    # Scramble all quantities forbidden to shared-reference predictors.
    altered = {k: v.copy() for k, v in d.items()}
    target_options = d["pairs"][~ref].ravel()
    for key in ("y", "seconds"):
        altered[key][target_options] = np.nan
    for key in ("y_all", "seconds_eval"):
        altered[key][:] = np.nan
    altered["y_eval"][d["pairs"][ref].ravel()] = np.nan
    base = evaluate(d)
    other = evaluate(altered)
    keep = base.method != "random_direct"
    pd.testing.assert_frame_equal(base[keep], other[keep])
    altered["y_eval"][target_options] *= .95
    altered["y_eval"][target_options[::2]] += .05
    other = evaluate(altered)
    pd.testing.assert_frame_equal(base[keep][["first", "hours"]], other[keep][["first", "hours"]])
    assert not base[keep].regret_pp.equals(other[keep].regret_pp)
    print("PASS no shared-policy changes on perturbing target acquisition values or scoring folds")
    logdet_dopt(d)
    # Cross-check the posterior contrast with a task-level ridge system and direct sums.
    table = pd.read_csv(out / "primary_by_budget.csv").set_index(["method", "budget"])
    q = np.flatnonzero(~ref)
    for method, order in (("agreement", d["order"]), ("greedy", d["greedy"]), ("exchange", d["exchange"])):
        for k in range(1, MAX_BUDGET+1):
            I = order[:k]
            observed = d["y"][d["pairs"][I]]
            responses = observed[:, 0] - observed[:, 1]
            H = d["K"][::2, ::2]
            pred = H[np.ix_(q, I)] @ np.linalg.solve(H[np.ix_(I, I)] + RIDGE/2 * np.eye(k), responses)
            costs = d["seconds"][d["pairs"][I]].sum()/3600
            losses, hits = [], []
            for t, prediction in zip(q, pred):
                obs = d["y_eval"][d["pairs"][t]]
                choice = 0 if prediction > TOL else 1
                if abs(prediction) <= TOL:
                    scores = obs
                else:
                    scores = obs[[choice]]
                losses.append(100 * (obs.max() - scores.mean()))
                hits.append(np.mean(scores + TOL >= obs.max()))
            row = table.loc[(method, k)]
            np.testing.assert_allclose([row.regret_pp, row.hit, row.hours],
                                       [np.mean(losses), np.mean(hits), costs], atol=1.e-9, rtol=0.)
    print("PASS all 24 primary design × budget scores via independent task-space ridge arithmetic")
    s = pd.read_csv(out / "summary.csv")
    assert len(s) == 140
    labels = ["release", "first_option", "second_option", "acquisition"]
    t = s.pivot(index=labels, columns="method", values="regret_pp")
    print("Agreement lower regret across %d overlapping scenarios" % len(t))
    print("vs greedy %d, exchange %d, both %d, better fixed %d" %
          ((t.agreement<t.greedy).sum(), (t.agreement<t.exchange).sum(),
           (t.agreement<np.minimum(t.greedy, t.exchange)).sum(),
           (t.agreement<np.minimum(t.always_first, t.always_second)).sum()))
    g = pd.read_csv(out / "primary_by_uploader.csv").pivot(
        index=["uploader", "count"], columns="method", values="regret_pp")
    w = g.index.get_level_values("count").to_numpy()
    for name in ("greedy", "exchange", "always_first"):
        delta = g.agreement - g[name]
        loo = ((w * delta).sum() - w * delta) / (w.sum() - w)
        print("Agreement minus %s, one target uploader omitted from scoring, range [%.8f, %.8f]" %
              (name, loo.min(), loo.max()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    check(args.cache, args.out)
