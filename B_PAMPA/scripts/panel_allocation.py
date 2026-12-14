"""Panel allocation and quantitative decoding for numerical option kernels.

The only dependency is NumPy. A menu is a sequence of at least two option
indices. A reference pair is an ordered (left, right) pair of such indices.
The caller supplies prefiltered, eligible references and their backbone IDs.
"""

import numpy as np

__all__ = ["PanelAllocator", "allocate", "decode"]


def _matrix(value, name):
    arr = np.asarray(value, dtype=float)
    if arr.ndim != 2 or min(arr.shape) < 1 or not np.isfinite(arr).all():
        raise ValueError(f"{name} must be a finite nonempty matrix")
    return arr


def _gram(value, name):
    arr = _matrix(value, name)
    if arr.shape[0] != arr.shape[1] or not np.allclose(arr, arr.T, atol=1e-10, rtol=1e-10):
        raise ValueError(f"{name} must be square and symmetric")
    return arr


def _ridge(value):
    if not np.isscalar(value) or not np.isfinite(value) or value <= 0:
        raise ValueError("ridge must be a positive finite scalar")
    return float(value)


def _indices(value, n, name, ndim=1):
    arr = np.asarray(value)
    if arr.ndim != ndim or arr.dtype.kind not in "iu" or not arr.size:
        raise ValueError(f"{name} must contain integer option indices")
    if np.min(arr) < 0 or np.max(arr) >= n:
        raise ValueError(f"{name} contains an option index outside the Gram matrix")
    return arr.astype(np.intp, copy=False)


def _pairs(value, n):
    pairs = _indices(value, n, "reference_pairs", ndim=2)
    if pairs.shape[1] != 2 or np.any(pairs[:, 0] == pairs[:, 1]):
        raise ValueError("Each reference must contain two different options")
    return pairs


def _contrasts(menus, n):
    """Assign equal weight to each menu, then each pair within a menu."""
    left, right, weight = [], [], []
    menus = list(menus)
    if not menus:
        raise ValueError("At least one menu is required")
    for row in menus:
        ix = _indices(row, n, "menu")
        if ix.size < 2 or np.unique(ix).size != ix.size:
            raise ValueError("A menu needs at least two options without duplicates")
        i, j = np.triu_indices(len(ix), 1)
        left.append(ix[i])
        right.append(ix[j])
        weight.append(np.full(len(i), 1.0 / (len(menus) * len(i))))
    return np.concatenate(left), np.concatenate(right), np.concatenate(weight)


def _alignment(state, features, menus):
    i, j, w = _contrasts(menus, len(state))
    x = (features[i] - features[j]) * np.sqrt(w[:, None])
    h = x @ x.T
    s = (state[np.ix_(i, i)] - state[np.ix_(i, j)]
         - state[np.ix_(j, i)] + state[np.ix_(j, j)]) * np.sqrt(np.outer(w, w))
    t = np.clip(np.sum(h*s)**2 / max(1e-30, np.sum(h*h) * np.sum(s*s)), 0., 1.)
    eig, basis = np.linalg.eigh(s)
    if eig[-1] <= 1e-12:
        return 0.
    modes = basis[:, eig >= eig[-1] * (1. - 1e-8)]
    projector = x @ np.linalg.pinv(x, rcond=1e-4)
    d = np.clip(np.sum((projector @ modes)**2) / modes.shape[1], 0., 1.)
    return float(max(0., np.sqrt(t*d) - np.sqrt((1.-t)*(1.-d))))


def _order(r, b, bonus, groups, k, a):
    """Maximize nested prefix utility by greedy addition and one exchange sweep."""
    if a >= 1. - 1e-12:
        rank = np.argsort(-np.round(bonus, 12), kind="stable")
        _, first = np.unique(groups[rank], return_index=True)
        return rank[np.sort(first)[:k]]

    def gain(chosen, candidates):
        # Schur update of logdet(R) and its derivative in direction B.
        block = np.ix_(chosen, chosen)
        cross = np.ix_(chosen, candidates)
        if len(chosen):
            beta = np.linalg.solve(r[block], r[cross])
            pivot = r[candidates, candidates] - np.sum(beta * r[cross], axis=0)
            trace = b[candidates, candidates] + np.sum(
                beta * (b[block] @ beta - 2*b[cross]), axis=0)
        else:
            pivot, trace = r[candidates, candidates], b[candidates, candidates]
        if not np.all(pivot > 0.):
            raise ValueError("A positive definite regularized covariance is required")
        return (1.-a)*(np.log(pivot) + trace/pivot) + a*bonus[candidates]

    chosen = np.empty(k, dtype=np.intp)
    available = np.ones(len(groups), dtype=bool)
    for slot in range(k):
        candidates = np.flatnonzero(available)
        chosen[slot] = candidates[gain(chosen[:slot], candidates).argmax()]
        available[groups == groups[chosen[slot]]] = False

    for slot in range(k):
        held = np.delete(chosen, slot)
        candidates = np.flatnonzero(~np.isin(groups, groups[held]))
        # Only the prefixes containing this slot change.
        utility = sum(gain(held[:n], candidates) for n in range(slot, k))
        winner = utility.argmax()
        incumbent = np.flatnonzero(candidates == chosen[slot]).item()
        if utility[winner] > utility[incumbent] + 1e-10:
            chosen[slot] = candidates[winner]
    return chosen


class PanelAllocator:
    """Cache structural inputs and the alignment coefficient across allocations.

    gram and state_gram are symmetric positive semidefinite option kernels
    of equal shape. nh_features is a finite matrix with one row per option.
    library_menus describes the unlabeled collection for the alignment step.
    Leave the input arrays unchanged for the lifetime of this object.
    """

    def __init__(self, gram, state_gram, nh_features, library_menus, *, ridge=0.25):
        self._gram = _gram(gram, "gram")
        self._state = _gram(state_gram, "state_gram")
        self._features = _matrix(nh_features, "nh_features")
        if self._state.shape != self._gram.shape or len(self._features) != len(self._gram):
            raise ValueError("Both kernels and features must use the same option rows")
        self._ridge = _ridge(ridge)
        self.coefficient = _alignment(self._state, self._features, library_menus)

    def allocate(self, reference_pairs, backbones, query_menus, k):
        """Return (row indices into reference_pairs, alignment coefficient).

        Select k references with distinct backbone IDs. Query and reference
        rows must be disjoint. The caller handles any other identity filters.
        """
        pairs = _pairs(reference_pairs, len(self._gram))
        labels = np.asarray(backbones)
        if labels.shape != (len(pairs),) or (labels.dtype.kind in "fc" and not np.isfinite(labels).all()):
            raise ValueError("Supply one nonmissing backbone ID per reference pair")
        _, groups = np.unique(labels, return_inverse=True)
        groups = groups.reshape(-1)
        if (isinstance(k, (bool, np.bool_)) or not isinstance(k, (int, np.integer))
                or k < 1 or k > len(np.unique(groups))):
            raise ValueError("k must be positive and at most the number of distinct backbones")
        i, j, w = _contrasts(query_menus, len(self._gram))
        if np.intersect1d(pairs, np.r_[i, j]).size:
            raise ValueError("Reference options cannot occur in query menus")
        left, right = pairs.T
        columns = self._gram[:, left] - self._gram[:, right]
        r = columns[left] - columns[right] + self._ridge*np.eye(len(pairs))
        c = columns[i] - columns[j]
        columns = self._state[:, left] - self._state[:, right]
        h = columns[i] - columns[j]
        cross = (c.T*w) @ h
        eig, vec = np.linalg.eigh((cross + cross.T) / 2.)
        positive = (vec * np.maximum(eig, 0.)) @ vec.T
        dx = self._features[left] - self._features[right]
        if np.any(np.diag(r) <= 0.):
            raise ValueError("Nonpositive regularized contrast variance")
        bonus = np.sum(dx*dx, axis=1) / np.diag(r)
        return _order(r, positive, bonus, groups, int(k), self.coefficient), self.coefficient


def allocate(gram, state_gram, nh_features, reference_pairs, backbones,
             query_menus, library_menus, k, *, ridge=0.25):
    """One-shot panel allocation. See PanelAllocator for input conventions."""
    planner = PanelAllocator(gram, state_gram, nh_features, library_menus, ridge=ridge)
    return planner.allocate(reference_pairs, backbones, query_menus, k)


def decode(gram, measured_pairs, differences, query_indices=None, *, query_cross=None, ridge=0.25):
    """Predict option scores using one measured left-minus-right difference per pair.

    Supply exactly one of query_indices or query_cross. The latter is a
    matrix of original-kernel values from new query options to the columns
    of gram. The returned vector follows the supplied query order.
    """
    g = _gram(gram, "gram")
    pairs = _pairs(measured_pairs, len(g))
    y = np.asarray(differences, dtype=float)
    if y.shape != (len(pairs),) or not np.isfinite(y).all():
        raise ValueError("Supply one finite left-minus-right difference per pair")
    if (query_indices is None) == (query_cross is None):
        raise ValueError("Supply exactly one of query_indices or query_cross")
    left, right = pairs.T
    columns = g[:, left] - g[:, right]
    if query_cross is None:
        cross = columns[_indices(query_indices, len(g), "query_indices")]
    else:
        raw = _matrix(query_cross, "query_cross")
        if raw.shape[1] != len(g):
            raise ValueError("query_cross must have one column per original option")
        cross = raw[:, left] - raw[:, right]
    system = columns[left] - columns[right] + _ridge(ridge)*np.eye(len(pairs))
    return cross @ np.linalg.solve(system, y)
