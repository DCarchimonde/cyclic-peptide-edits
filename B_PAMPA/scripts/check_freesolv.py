"""Supplementary fixed-plan diagnostics after the primary FreeSolv replay."""
import argparse
from pathlib import Path
import csv
import itertools
import numpy as np

from freesolv_transfer import inputs, source, fields, experimental, save


def independent_value(m, take, mu, y, radius):
    """Independent replay using explicit transfers. Return one menu's regret and hit."""
    best = m[mu[m] >= max(mu[m]) - 1.e-7]
    p = dict.fromkeys(map(int, best), 1./len(best))
    read = sorted(set(m).intersection(take))
    if len(read) > 1:
        j = max(read, key=lambda h: y[h]-radius[h])
        for t in best:
            if t in read and y[t]+radius[t] < y[j]-radius[j]:
                p[j] = p.get(j, 0.) + p.pop(t)
    return np.array([sum(f*(max(y[m])-y[h]) for h, f in p.items()),
                     sum(f for h, f in p.items() if y[h] >= max(y[m])-1.e-7)])


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def check(cache, out, destination):
    path = source(cache, False)
    ids, menus, mu, _ = inputs(path)
    index = {uid: i for i, uid in enumerate(ids)}
    plans = read(out / "plans.csv")
    results = read(out / "summary.csv")
    exact_default = "Experimental uncertainty not presently available, so assigned a default value."
    print("Eligible records with sole default note",
          sum(row[0] in index and row[-1] == exact_default for row in fields(path)))
    candidates = []
    eligible = {"coverage_random_ties": [], "exposure_random_ties": []}
    for i, m in enumerate(menus):
        ranked = sorted(m, key=lambda k: (-mu[k], k))
        a, b = ranked[:2]
        candidates.append((mu[a]-mu[b], tuple(sorted((a, b)))))
        # At 96 reads each optimal plan exposes the whole prior mass in exactly 48 menus.
        top = set(m[mu[m] >= max(mu[m])-1.e-7])
        if len(m) == 2:
            eligible["coverage_random_ties"].append((i, [tuple(m)]))
        eligible["exposure_random_ties"].append(
            (i, [pair for pair in itertools.combinations(m, 2) if top <= set(pair)]))
    margin = set(itertools.chain.from_iterable(pair for _, pair in sorted(candidates)[:48]))
    assert len(margin) == 96 and len(eligible["coverage_random_ties"]) == 70
    assert all(items for pool in eligible.values() for _, items in pool)
    y, uncertainty = experimental(path, ids)
    checks, summaries = 0, []
    rng = np.random.default_rng(475190)
    # The same 20,000 resamples across all fixed policies. No re-optimization or new outcomes.
    weights = rng.multinomial(len(menus), np.full(len(menus), 1./len(menus)), size=20000) / len(menus)
    for name, radius in (("zero", np.zeros_like(y)), ("reported", uncertainty)):
        evaluated = {}
        def values(take):
            return np.asarray([independent_value(m, take, mu, y, radius) for m in menus])
        for p in plans:
            take = {index[uid] for uid in p["ids"].split()}
            actual = values(take)
            ref = [r for r in results if r["radius"] == name and p["percent"] == r["percent"]
                   and p["policy"] == r["policy"]]
            assert len(ref) == 1
            expected = [float(ref[0][k]) for k in ("regret", "hit")]
            np.testing.assert_allclose(actual.mean(axis=0), expected, atol=1.e-10, rtol=0.)
            checks += 1
            if p["percent"] == "25" or p["policy"] == "prior":
                evaluated[p["policy"]] = actual
        evaluated["smallest_margin"] = values(margin)
        for key, pool in eligible.items():
            # Exact marginalization over uniformly chosen menus and then local eligible pairs.
            expected = evaluated["prior"].copy()
            selection_prob = 48. / len(pool)
            for i, choices in pool:
                local = np.mean([independent_value(menus[i], pair, mu, y, radius)
                                 for pair in choices], axis=0)
                expected[i] += selection_prob * (local - expected[i])
            evaluated[key] = expected
        for key, vals in evaluated.items():
            delta = evaluated["gaussian"][:, 0] - vals[:, 0]
            qlo, qhi = np.quantile(weights @ delta, [.025, .975])
            loo = (delta.sum() - delta) / (len(delta)-1)
            summaries.append(dict(radius=name, comparator=key, regret=vals[:, 0].mean(),
                                  hit=vals[:, 1].mean(), gaussian_minus_comparator=delta.mean(),
                                  leave_one_min=loo.min(), leave_one_max=loo.max(),
                                  resample_q025=qlo, resample_q975=qhi,
                                  gaussian_lower=int((delta < -1e-10).sum()),
                                  gaussian_higher=int((delta > 1.e-10).sum())))
    print("PASS independent checks of regret and hit for rows", checks)
    save(destination, summaries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--destination", type=Path, required=True)
    args = parser.parse_args()
    check(args.cache, args.out, args.destination)
