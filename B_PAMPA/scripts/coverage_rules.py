"""B_23. Compare menu acquisition rules at exactly the B_21 cover_gap bill.

Inputs are a local block in its original order and a seeded NumPy Generator.
Only structures, frozen prior scores and menu metadata enter the design.
"""
from collections import Counter

import numpy as np

import measure_reuse
import query_design
import support_design as base


def _take(order, keys, target):
    """Take the first eligible rows of a ranking without replacement."""
    need = target.copy()
    selected = []
    for i in order:
        key = keys[i]
        if need[key] > 0:
            selected.append(i)
            need[key] -= 1
    if any(need.values()):
        raise ValueError("Menu quotas cannot be filled")
    return np.asarray(selected, dtype=int)


def _uniform(gram, u, v, sizes, backbones, target):
    """B_21 coverage objective with all parent weights set to one.

    Retain prior-defined top-two contrasts, self-coverage, cross-backbone
    restriction, gain per site and first-index tie breaking. Restrict the
    affordable set to the remaining size quotas from the frozen design.
    """
    cov = query_design.contrast_kernel(gram, u, v, u, v)
    var = np.maximum(np.diag(cov), 0.)
    denom = var[:, None] * (var[None, :] + base.RIDGE)
    affinity = np.divide(cov**2, denom, out=np.zeros_like(cov), where=denom > 1e-14)
    affinity[backbones[:, None] == backbones[None, :]] = 0.
    np.fill_diagonal(affinity, 1.)
    if not np.isfinite(affinity).all():
        raise ValueError("Non-finite structural affinity")
    need = target.copy()
    chosen = []
    permitted = np.isin(sizes, list(need))
    weights = np.ones(len(sizes))
    covered = np.zeros(len(sizes))
    for _ in range(sum(target.values())):
        if not permitted.any():
            raise ValueError("Structural selection exhausted its quotas")
        gain = (weights @ np.maximum(affinity-covered[:, None], 0.)) / sizes
        i = int(np.argmax(np.where(permitted, gain, -np.inf)))
        chosen.append(i)
        covered = np.maximum(covered, affinity[:, i])
        permitted[i] = False
        need[sizes[i]] -= 1
        if need[sizes[i]] == 0:
            permitted[sizes == sizes[i]] = False
    return np.asarray(chosen, dtype=int)


def plans(gram, prior, sizes, starts, backbones, protocols, cap, rng) -> dict[str, np.ndarray]:
    """Return block-local parent indices. A cap is in variant measurements.

    All five arms buy the same number of entire menus of each size.
    quota_matched additionally fixes the joint sublibrary-by-size counts.
    Draw order is fixed: margin tie breakers, random order, stratified order.
    """
    gram, prior = np.asarray(gram), np.asarray(prior)
    sizes, starts = np.asarray(sizes), np.asarray(starts)
    backbones, protocols = np.asarray(backbones), np.asarray(protocols)
    if (sizes.ndim != 1 or sizes.size == 0 or sizes.dtype.kind not in "iu"
            or starts.dtype.kind not in "iu" or (sizes < 2).any()
            or any(a.shape != sizes.shape for a in (starts, backbones, protocols))
            or not np.array_equal(starts, np.cumsum(sizes)-sizes)
            or prior.shape != (int(sizes.sum()),) or not np.isfinite(prior).all()
            or gram.shape != (prior.size, prior.size)
            or not isinstance(cap, (int, np.integer)) or cap < 0):
        raise ValueError("Invalid B_23 block, option offsets or cap")
    frozen, spent = measure_reuse.coverage_plan(gram, prior, sizes, starts, backbones, cap)
    if spent > cap:
        raise ValueError("Frozen design exceeds the cap")
    target = Counter(sizes[frozen])
    strata = list(zip(protocols, sizes, strict=True))
    quota = Counter(strata[i] for i in frozen)
    pairs = [np.argsort(-prior[i:i+n], kind="stable")[:2]+i for i,n in zip(starts,sizes)]
    u, v = np.asarray(pairs).T
    gaps = prior[u]-prior[v]
    margin_order = np.lexsort((rng.random(len(sizes)), gaps))
    output = {
        "cover_gap": frozen,
        "margin_matched": _take(margin_order, sizes, target),
        "random_matched": _take(rng.permutation(len(sizes)), sizes, target),
        "quota_matched": _take(rng.permutation(len(sizes)), strata, quota),
        "cover_uniform": _uniform(gram, u, v, sizes, backbones, target),
    }
    for name, idx in output.items():
        if (idx.ndim != 1 or len(np.unique(idx)) != len(idx)
                or (idx < 0).any() or (idx >= len(sizes)).any()
                or Counter(sizes[idx]) != target or int(sizes[idx].sum()) != spent):
            raise ValueError(f"Unmatched menu sizes or expenditure in {name}")
    if Counter(strata[i] for i in output["quota_matched"]) != quota:
        raise ValueError("Sublibrary-by-size counts changed")
    return output
