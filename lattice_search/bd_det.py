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

__all__ = ['x_pivots', 'y_pivots', 'dim', 'log2_det', 'log2_det_x_only',
           'margin', 'delta_max', 'from_instance']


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


def log2_det(log2N, log2e, delta, m, t, log2_X=None, log2_Y=None):
    """log2 |det| for X = N^delta, Y = 4*sqrt(N) (i.e. log2Y = log2N/2 + 2).

    The +2 matches instance.gen_rsa (Y = 4*isqrt(N)+1); it is not cosmetic -- the
    y-exponent summed over all rows is O(m^2), so one bit of log2Y shifts log2det
    by O(m^2) bits and would silently corrupt every delta_max by ~1e-3.

    log2_X / log2_Y override the effective root bounds. They default to None,
    which reproduces the historic behaviour exactly, so every existing caller and
    every recorded number stays valid. They exist for the E8 information-delta
    study: knowing the high bits of a root shrinks its bound, and the cost of that
    knowledge is exactly these two numbers.
    """
    lx = delta * log2N if log2_X is None else float(log2_X)
    ly = (0.5 * log2N + 2.0) if log2_Y is None else float(log2_Y)
    total = 0.0
    for k, _i, a, b in x_pivots(m):
        total += a * lx + b * ly + (m - k) * log2e
    for k, _j, a, b in y_pivots(m, t):
        total += a * lx + b * ly + (m - k) * log2e
    return total


def log2_det_x_only(log2N, log2e, delta, m):
    return log2_det(log2N, log2e, delta, m, 0)


def from_instance(instance, delta, m, t):
    """Exact-convention margin for a real Instance (G1-safe).

    The plain margin() defaults assume log2X = delta*log2N and log2Y = log2N/2+2,
    which differs from a concrete instance by up to ~40 bits at dim 14 (X is
    built as 1 << int(bits*delta), and Y = 4*isqrt(N)+1 is not exactly 4*sqrt(N)).
    That gap is a convention, not an error, but every phase-diagram point must be
    reproducible against FLINT, so this helper takes the instance's own bounds.
    """
    return margin(instance.log2_N, instance.log2_e, delta, m, t,
                  log2_X=log2(instance.X), log2_Y=log2(instance.Y))


def margin(log2N, log2e, delta, m, t, log2_X=None, log2_Y=None):
    """Howgrave-Graham margin in bits (same formula as lattice.SuccessCondition).

    log2_X / log2_Y optionally override the root bounds; see log2_det.
    """
    w = dim(m, t)
    lhs = (log2_det(log2N, log2e, delta, m, t, log2_X=log2_X, log2_Y=log2_Y)
           / w + (w - 1) / 4.0)
    rhs = m * log2e - 0.5 * log2(w)
    return rhs - lhs


def delta_max(log2N, log2e, m, t_max=None, lo=0.10, hi=0.45, iters=40,
              log2_X=None, log2_Y=None):
    """Bisection on delta with t optimised at every probe.

    log2_X / log2_Y are threaded through to margin(); see log2_det.
    """
    t_max = t_max if t_max is not None else m + 1

    def best(d):
        return max(margin(log2N, log2e, d, m, t, log2_X=log2_X, log2_Y=log2_Y)
                   for t in range(0, t_max + 1))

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