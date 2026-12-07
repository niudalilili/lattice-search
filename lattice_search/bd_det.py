"""Closed-form determinant for the canonical BD shift family.

Family (both blocks carry e^(m-k)):
    x-shifts:  x^i * f^k * e^(m-k),  k = 0..m, i = 0..m-k
    y-shifts:  y^j * f^k * e^(m-k),  k = 0..m, j = 1..t

Ordering: descending y-degree, then ascending x-degree. Under this order every
row's leading monomial is its pivot and all other monomials of the row sit to the
right, so the basis is triangular and

    det = prod_{rows} ( leading_coeff * X^a * Y^b * e^(m-k) )

with leading_coeff = (-1)^k for both blocks (the (-xy)^k / (-y)^k term).

Keeping this analytic is not a shortcut for its own sake: it makes the parameter
search (hundreds of thousands of (m,t,delta) evaluations) instant, and the numeric
FLINT determinant stays in tests as the G1 cross-check.
"""
from math import log2

__all__ = ['x_pivots', 'y_pivots', 'dim', 'log2_det', 'log2_det_x_only']


def x_pivots(m):
    """(k, i, a, b) for x-shift rows: pivot monomial (i+k, k)."""
    for k in range(m + 1):
        for i in range(m - k + 1):
            yield k, i, i + k, k


def y_pivots(m, t):
    """(k, j, a, b) for y-shift rows: pivot monomial (k, j+k)."""
    for k in range(m + 1):
        for j in range(1, t + 1):
            yield k, j, k, j + k


def dim(m, t):
    return (m + 1) * (m + 2) // 2 + (m + 1) * t


def log2_det(log2N, log2e, delta, m, t):
    """log2 |det| for X = N^delta, Y = 4*sqrt(N) (i.e. log2Y = log2N/2 + 2).

    The +2 matches instance.gen_rsa (Y = 4*isqrt(N)+1); it is not cosmetic -- the
    y-exponent summed over all rows is O(m^2), so one bit of log2Y shifts log2det
    by O(m^2) bits and would silently corrupt every delta_max by ~1e-3.
    """
    lx = delta * log2N
    ly = 0.5 * log2N + 2.0
    total = 0.0
    for k, _i, a, b in x_pivots(m):
        total += a * lx + b * ly + (m - k) * log2e
    for k, _j, a, b in y_pivots(m, t):
        total += a * lx + b * ly + (m - k) * log2e
    return total


def log2_det_x_only(log2N, log2e, delta, m):
    return log2_det(log2N, log2e, delta, m, 0)


def margin(log2N, log2e, delta, m, t):
    """Howgrave-Graham margin in bits (same formula as lattice.SuccessCondition)."""
    w = dim(m, t)
    lhs = log2_det(log2N, log2e, delta, m, t) / w + (w - 1) / 4.0
    rhs = m * log2e - 0.5 * log2(w)
    return rhs - lhs


def delta_max(log2N, log2e, m, t_max=None, lo=0.10, hi=0.45, iters=40):
    """Bisection on delta with t optimised at every probe."""
    t_max = t_max if t_max is not None else m + 1

    def best(d):
        return max(margin(log2N, log2e, d, m, t) for t in range(0, t_max + 1))

    if best(hi) > 0:
        return hi
    if best(lo) <= 0:
        return lo
    for _ in range(iters):
        mid = (lo + hi) / 2
        if best(mid) > 0:
            lo = mid
        else:
            hi = mid
    return lo