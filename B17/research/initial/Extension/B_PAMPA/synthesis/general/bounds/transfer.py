"""Paired, fixed-policy total-variation sensitivity of transfer across panels."""
from bisect import bisect_left
from math import fsum, isfinite


def stress(d, weights=None, floor=None, radius=.1, outside=None):
    """Return nominal advantage, its worst value at radius, and first zero crossing.

    d[h] = best paid score of the adaptive policy minus that of the static
    policy on historical row h. Weights are normalized, zero-mass rows ignored.
    floor=None restricts reweighting to observed support. With a supplied
    global lower bound, outside additionally caps total off-support probability
    (default 1). The latter cap stays fixed throughout the radius sweep.
    break_even is 0.0 if nominal <= 0 and None if no TV radius reaches <= 0.
    """
    data = list(map(float, d))
    w = [1.] * len(data) if weights is None else list(map(float, weights))
    e = float(radius)
    eta = 1. if outside is None else float(outside)
    if not (0 <= e <= 1 and 0 <= eta <= 1):
        raise ValueError("radius and outside must lie in [0, 1]")
    if len(data) != len(w) or not all(isfinite(a) for a in data):
        raise ValueError("finite paired gains and equal input lengths required")
    if not all(isfinite(t) and t >= 0 for t in w) or not any(w):
        raise ValueError("weights must be nonnegative, finite, and have positive sum")
    rows = sorted((a, t) for a, t in zip(data, w) if t > 0)
    low = rows[0][0]
    B = low if floor is None else float(floor)
    if not isfinite(B) or B > low:
        raise ValueError("floor exceeds a gain on the nominal support or is nonfinite")
    total = fsum(t for _, t in rows)
    mu = fsum(a * (t / total) for a, t in rows)
    # Keep the smallest 1-e mass. Store a cumulative integral of excess
    # above the smallest observed gain. An adversary can put at most eta
    # of the removed mass at the off-support floor.
    cum, area = [0.], [0.]
    for a, t in rows:
        p = t / total
        cum.append(cum[-1] + p)
        area.append(area[-1] + p * (a - low))
    cum[-1] = max(1., cum[-1])

    def bound(r):
        if r == 0.:
            return mu
        remaining = 1. - r
        q = min(r, eta)
        if remaining == 0.:
            return (1. - q) * low + q * B
        j = bisect_left(cum, remaining) - 1
        excess = (remaining - cum[j]) * (rows[j][0] - low)
        return fsum(((1. - q) * low, q * B, area[j], excess))

    if mu <= 0.:
        crossing = 0.
    elif bound(1.) > 0.:
        crossing = None
    elif low == 0. and (eta == 0. or B == 0.):
        crossing = fsum(t for a, t in rows if a > 0.) / total
    else:
        left, right = 0., 1.
        for _ in range(56):
            middle = (left + right) / 2.
            if bound(middle) > 0.:
                left = middle
            else:
                right = middle
        crossing = right
    return {'nominal': mu, 'lower': bound(e), 'break_even': crossing}
