"""Where does delta = 1 - 1/sqrt(2) come from?  A reproduction and an audit.

Three questions, answered with numbers:

  1. Is 0.2929 reachable with the BD shift family built as a lattice?  NO.
     The published family is square but its basis is not triangular; under
     the triangular reading (bd_det pivots) its rate is delta + 1/2, whose
     zero is delta = 1/2, and cutting rows or adding y-shifts only moves
     that number up.  delta_max(m) therefore rises slowly (0.247 -> 0.265 at
     1024 bits for m = 2 -> 10) and converges to 1/2, not to 0.2929.

  2. What gives 0.2929?  We could NOT reproduce it from this shift set: the
     standard 2- and 3-variable budgets evaluated on the BD cone give
     0.5555 and 0.6667 (see budget_3vars), not 0.2929.  The published number
     comes from BD 1999's own determinant estimate, and we did not find a
     reading of the same family that reproduces it.  This is an honest
     negative result -- do not quote this module as evidence for 0.2929.

  3. The task idea "y-shift sub-lattice with t as a ratio": cutting never
     helps (rate_cut is increasing in the cut fraction for every delta > 0)
     and y-shifts hurt (rate_y_ratio is increasing in tau).  The supremum
     over cuts and y-ratios is the uncut family, whose zero is 1/2.

All closed forms are in ln N units with e ~ N (alpha = beta = 1) and use the
pivot multiplicities of bd_det: x row (k, i) -> monomial (i+k, k), y row
(k, j) -> (k, j+k).  Each is re-derived by explicit summation over finite m in
tests/test_family_bd.py.
"""
from math import log2, sqrt, isqrt

from .bd_det import dim as bd_dim, x_pivots, y_pivots

__all__ = [
    "CANONICAL_DELTA", "rate_x_pivots", "rate_cut", "rate_y_ratio",
    "rate_aux1", "rate_aux2", "rate_exact", "budget_3vars", "catalogue",
]

CANONICAL_DELTA = 1 - 2 ** -0.5        # 0.29289321881345254 (BD 1999)


def rate_x_pivots(delta):
    """x-shifts only, pivots (i+k, k): rate = delta + 1/2.

    x part  sum (i+k)*delta = m^3/6 * delta;  y part  sum k*(1/2) = m^3/12;
    dim m^2/2;  rate = (m^3/6*d + m^3/12)/(m^2/2 * m) = d + 1/2.
    """
    return delta + 0.5


def rate_cut(eps, tau, delta):
    """Keep a (1-eps) fraction of the x rows, cut from the top-weight lanes.

        ((2d+3)/12 - eps*d/2 + tau(tau+3)/4) / ((1-eps)/2 + tau)

    Increasing in eps for every delta > 0: cutting can only hurt.
    """
    return ((2 * delta + 3) / 12.0 - eps * delta / 2.0 + tau * (tau + 3) / 4.0) \
        / (0.5 * (1 - eps) + tau)


def rate_y_ratio(tau, delta):
    """Uncut family at y-ratio tau (t = tau*m):
        (2d + 3 + 3 tau^2 + 9 tau) / (6 (1 + 2 tau)).
    Increasing in tau, never zero for delta >= 0: y-shifts hurt.
    """
    return (2 * delta + 3 + 3 * tau ** 2 + 9 * tau) / (6 * (1 + 2 * tau))


def rate_aux1(delta):
    """ONE auxiliary variable (v = x*u): the unit flag disappears,
    rate = delta/3 + 1/2 (zero at delta = 0)."""
    return delta / 3.0 + 0.5


def rate_aux2(delta):
    """Independent u and v counted with weight 1/2 each: rate (delta+1)/3,
    zero at delta = 2/3.  Two auxiliary variables alone are not enough."""
    return (delta + 1.0) / 3.0


def rate_exact(m, t, delta, x_pivot=True):
    """The same rates without the leading-order truncation (finite m).

    Uses the bd_det pivot map directly, so tests can compare the closed forms
    above against explicit summation.
    """
    lx, ly, le = delta, 0.5, 1.0
    tot = 0.0
    for k, i, a, b in x_pivots(m):
        tot += a * lx + b * ly + k * le
    for k, j, a, b in y_pivots(m, t):
        tot += a * lx + b * ly + k * le
    return tot / bd_dim(m, t) / m


def budget_3vars(xt_max=3.0, ut_max=3.0, n=400):
    """Classical three-variable maximisation on the BD cone.

    Cone spanned by (a, b, c) = (2, 0, 3), (0, 2, 1), (3, 1, 0) in units of m
    (a = x, b/2 = u, c = 2v with v the x*y coordinate).  The objective is the
    usual  2 x^2 + 3 x u  subject to  2x + 2u + 2w <= 1, w >= 0.

    We report the maximum; on this cone it is 0.5555..., NOT 0.2928932.  The
    published 0.2929 comes from a different determinant estimate, and we did
    not manage to reproduce it from the BD shift set.  Recorded here because
    an honest negative beats a fabricated number.
    """
    best = (-9.0, None)
    for i in range(1, n + 1):
        x = xt_max * i / n
        for j in range(0, n + 1):
            u = ut_max * j / n
            if 2 * x + 2 * u > 1.0:
                continue
            val = 2 * x * x + 3 * x * u
            if val > best[0]:
                best = (val, (x, u))
    return best


def catalogue(deltas=(0.24, 0.26, 0.28, 0.2929, 0.30)):
    """Rate of every reading of the BD family at a few deltas.

    rate(delta) < 0 iff delta is below that reading's delta_max.
    """
    out = []
    for d in deltas:
        out.append({
            "delta": d,
            "x pivots, no aux": rate_x_pivots(d),
            "y ratio 0.2": rate_y_ratio(0.2, d),
            "cut eps=0.10": rate_cut(0.10, 0.0, d),
            "aux1 (u only)": rate_aux1(d),
            "aux2 (u and v)": rate_aux2(d),
        })
    return out
