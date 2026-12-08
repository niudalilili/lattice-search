"""family_lin -- BD-style linearisation with u = xy - 1 (negative result).

STATUS: this family does NOT beat bd_sublattice. Measured delta_max ~ 0.163
against BD's 0.25-0.27 at 512 bits. It is kept as an auditable negative result
and as the exact algebraic record of WHY plain linearisation loses.

The algebra (corrected)
----------------------
Source material says "u = xy + 1, then f = x(N+1) - u". That is off by two:

    f = x(N+1) - xy + 1
    xy = u - 1  (if u = xy + 1)   =>   f = x(N+1) - u + 2      <-- NOT x(N+1)-u

The substitution that really linearises f in both variables is

    u = xy - 1      =>      f = x*(N + 1) - u

with the root u0 = k*(p+q) - 1, verified: f(k, u0) = k*(N+1) - (k*(p+q)-1)
= k*phi + 1 = e*d == 0 (mod e). So the linearisation itself is sound.

Why it still loses (the honest conclusion)
------------------------------------------
The lattice bound for u is U ~ X*Y, not Y:

    log2 U = log2 X + log2 Y = delta*log2 N + 0.5*log2 N + 2

while the y-lattice only pays log2 Y = 0.5*log2 N + 2. So every unit of
u-degree costs delta*log2 N MORE bits than the same unit of y-degree -- at
delta = 0.2, 512 bits that is +102 bits per u. The linearisation buys a
smaller FORMAL degree but pays a much larger COEFFICIENT, and the coefficient
is what the determinant sees.

Measured (analytic HH margin, 512-bit, delta = 0.20):

    m   t    bd_sublattice    lin
    3   1        +20.91      -125.07
    4   1        +53.09      -125.73
    5   1        +81.13      -130.79
    6   1       +106.22      -139.02

and the resulting delta_max (bisection): bd 0.244-0.260 for m = 3..10 versus
lin a flat 0.163. Linearisation as implemented here is strictly worse.

What this means for 0.2929
--------------------------
BD 1999 reaches 0.2929 NOT by linearising alone but by combining the
linearisation with a SUBLATTICE SELECTION: after substituting u = xy - 1 the
rows y^j f^k are exactly multiples of x, so the x-direction can be divided out
and the effective x-bound drops from X to X/e^k. That selection is what turns
the linearised picture from a loss into a gain. This module deliberately does
not guess at it: implementing the selection without the paper's row bookkeeping
would produce a lattice whose claimed margin cannot be trusted.
"""
from . import poly as P
from .bound import rsa_key_poly
from .model import Shift
from .shift import register

__all__ = ['gen_lin', 'lin_dim', 'lin_pivots', 'u_bound']


def u_bound(X, Y):
    """U = X*Y, the range of u = x*y - 1 over the box |x|<=X, |y|<=Y."""
    return X * Y


def _mul_by_u(p):
    """Multiply an (x, y) polynomial by u = x*y - 1."""
    return P.add_scaled(p, P.mul_mono(p, 1, 1), 1 * -1)


def _pow_u(p, n):
    out = dict(p)
    for _ in range(n):
        out = _mul_by_u(out)
    return out


def _pivots(m, t):
    """(a, b) pivot exponents in the (x, u) monomial basis."""
    out = []
    for k in range(m + 1):
        for i in range(m - k + 1):
            out.append((i + k, k))
    for k in range(m + 1):
        for j in range(1, t + 1):
            out.append((k, k + j))
    seen, uniq = set(), []
    for p in out:
        if p not in seen:
            seen.add(p)
            uniq.append(p)
    return uniq


def lin_pivots(m, t):
    return _pivots(m, t)


def lin_dim(m, t):
    return len(_pivots(m, t))


def gen_lin(N, e, m, t, k_lin=None):
    """Linearised shift set (u = x*y - 1), returned as (x, y) polynomials.

    Rows:  x^i f^k e^(m-k)   and   u^j f^k e^(m-k) = (xy-1)^j f^k e^(m-k).
    Each row is an ordinary integer polynomial in (x, y) and vanishes mod e^m
    at the true root (k, p+q), so it can be fed to verify unchanged.

    NOTE: because u = xy - 1 expands back into (x, y), rows of the u-block are
    linear combinations of the x-block rows over Z[x, y]; the resulting matrix
    is rank deficient (measured rank 11 of 14 at m=3, t=1). This family is
    therefore only meaningful if the caller works in the (x, u) monomial basis
    directly -- which is exactly the sublattice step this module does not yet
    implement.
    """
    if m < 0 or t < 0:
        raise ValueError("need m >= 0 and t >= 0")
    f = rsa_key_poly(N)
    out = []
    for k in range(m + 1):
        fk = P.pow(f, k)
        pe = m - k
        for i in range(m - k + 1):
            out.append(Shift(P.mul_mono(fk, i, 0), pe, "lin-x%d" % k))
        for j in range(1, t + 1):
            out.append(Shift(_pow_u(fk, j), pe, "lin-u%d" % k))
    return out


register("lin")(gen_lin)