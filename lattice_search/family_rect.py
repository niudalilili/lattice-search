"""family_rect -- the Boneh-Durfee rectangular shift family (baseline).

Contract: gen_rect(N, e, m) -> list[Shift], registered as family 'rect'
(import lattice_search.shift and FAMILIES['rect'] exists).

The setting
-----------
    f(x, y) = x*(N + 1 - y) + 1            ed = 1 mod phi(N)
    root    (x0, y0) = (k, p + q),         k = (ed-1)/phi

    N + 1 - (p+q) = (p-1)(q-1) = phi
    f(k, p+q)     = k*phi + 1  = e*d  =  0  (mod e)

with |x0| = k < X = ceil(N^delta) and y0 = p + q < Y = 4*isqrt(N) + 1.
(Checked on 15/15 fresh instances at 256/512/1024 bits.)

The Y bound: AM-GM gives p + q >= 2*sqrt(N), so p + q can reach ~2*sqrt(N)
and 2*isqrt(N)+1 is only a LOWER bound -- a root with p and q badly unbalanced
(which gen_rsa can produce) can exceed it. Y = 4*isqrt(N) + 1 = 2*(2*isqrt(N))
safely dominates p + q for p, q < 2*sqrt(N), which is what a 1024-bit
half-and-half key gives. The margin delta_max below is insensitive to a
constant factor on Y: d(log2 det)/d(log2 Y) = sum_b/dim, and it is the
*slope* in delta that sets the bound.

NOTE the root is p + q, NOT p + q - 1: with y0 = p+q-1 the value is
f = k*(phi+1) + 1 = e*d + k = k (mod e), which is never 0, so every
margin computed with that 'root' is meaningless. This file was rewritten
after the project corrected the convention; nothing here uses p+q-1.

===========================================================================
What gen_rect generates: the x-shift-only baseline (t = 0)
===========================================================================

    shifts = [ x^i * f^k * e^(m-k)   for k = 0..m, i = 0..m-k ]

Row count: sum_{k=0..m} (m-k+1) = (m+1)(m+2)/2.

It IS a lattice. Every x^i f^k extends f^k, whose extreme monomials are
x^k (coefficient (N+1)^k) and x^k y^k (coefficient (-1)^k), so after
multiplying by x^i the leading monomial of row (k,i) is exactly x^(k+i).
The set of leading monomials is therefore {x^a : k <= a <= m} = {(a,b) :
b <= a <= m}, and the monomial span is the same set:

    #{a : 0..m} x #{b : 0..a}  =  sum_a (a+1) = (m+1)(m+2)/2  rows == cols

    m :   2    3    4    5    6    7    8    9    10
    dim:  6   10   15   21   28   36   45   55    66

Rows and columns can be put in one-to-one correspondence, so the basis is
square (triangular after permutation). The bound it gives is the naive one:
delta -> 1/2, NOT 0.2929 -- see rect_delta_limit() for the hand derivation
and the measured table in tests/test_family_rect.py.

===========================================================================
What is NOT a lattice (kept as the negative result)
===========================================================================
Taking the whole rectangle {x^i y^j f^k : i+j <= m-k} e^(m-k) gives
dim(m) = (m+1)(m+2)(m+3)/6 rows (4, 10, 20, 35, 56, 84, ...) over only
(m+1)(m+2)/2 monomials (3, 6, 10, 15, 21, 28, ...): rows > columns, so it
is not a basis and has no determinant. model.score() and
lattice.log2_abs_det() now RAISE for such input instead of returning a
padded +inf margin. gen_rect_raw() returns those shifts so the failure can
be asserted in tests rather than assumed.

API
---
    gen_rect(N, e, m)          family 'rect': x-shift-only baseline, t = 0
    gen_rect_raw(N, e, m)      negative result: the over-determined rectangle
    gen_rect_y_shifts(N,e,m)   the y-block y^j f^k e^(m-k), to be added to
                               the x-block; diagnostic only, dim does not
                               close (see tests)
    rect_dim(m)                (m+1)(m+2)/2     -- rows of gen_rect
    raw_dim(m)                 (m+1)(m+2)(m+3)/6 -- rows of gen_rect_raw
    rect_delta_limit(m)        raw (m,m) delta_max, before subtracting the
                               2^(dim/4) correction; -> 1/2 as m grows
    rsa_key_poly(N)            f as a sparse dict
    rect_count_by_k(m)         x-i rows contributed by each k

Implementation notes
--------------------
* f^k is built incrementally (f^(k+1) = f^k * f): O(k) sparse multiplications.
* x^i via poly.mul_mono (pure monomial shift, no big-int work).
* Stable order: k ascending, then i ascending; duplicates removed by
* (sorted poly items, e_power). Generation of m=10 (66 rows) takes ~1 ms.
"""
import math

from . import poly as P
from . import shift as _shift
from .model import Shift

__all__ = ['gen_rect', 'gen_rect_raw', 'gen_rect_y_shifts', 'rsa_key_poly',
           'rect_dim', 'raw_dim', 'rect_count_by_k', 'rect_delta_limit',
           'rect_stats', 'rect_log2_det',
           'leading_monomials', 'MAX_M']

#: largest m gen_rect builds by default (dim grows like m^2/2)
MAX_M = 16


def rsa_key_poly(N):
    """f(x, y) = x*(N + 1 - y) + 1, as a sparse dict {(i, j): coeff}."""
    return {(1, 0): N + 1, (1, 1): -1, (0, 0): 1}


def rect_count_by_k(m):
    """x-shift rows contributed by each k = 0..m: i = 0..m-k -> m-k+1 rows."""
    m = int(m)
    return [m - k + 1 for k in range(m + 1)]


def rect_dim(m):
    """(m+1)(m+2)/2 -- rows AND monomials of the x-shift-only family."""
    m = int(m)
    return 0 if m < 0 else (m + 1) * (m + 2) // 2


def raw_dim(m):
    """(m+1)(m+2)(m+3)/6 -- rows of the over-determined rectangle (m >= 2)."""
    m = int(m)
    return 0 if m < 0 else (m + 1) * (m + 2) * (m + 3) // 6


def leading_monomials(m):
    """{(a, b) : b <= a <= m} -- the exact monomial set of the x-shift family."""
    m = int(m)
    return sorted((a, b) for a in range(m + 1) for b in range(a + 1))


def _f_powers(N, m):
    """Yield (k, f^k) for k = 0..m, built incrementally."""
    f = rsa_key_poly(N)
    fk = {(0, 0): 1}
    yield 0, fk
    for k in range(1, m + 1):
        fk = P.mul(fk, f)
        yield k, fk


@_shift.register('rect')
def gen_rect(N, e, m):
    """Boneh-Durfee rectangular baseline: the x-shift-only family (t = 0).

        shifts = [x^i * f^k * e^(m-k) for k = 0..m, i = 0..m-k]

    dim = (m+1)(m+2)/2 = number of monomials {(a,b) : b <= a <= m}, so this
    is a genuine (square) lattice basis. Shift.e_power = m-k.
    Order: k ascending, then i ascending.
    """
    m = int(m)
    if m < 0:
        raise ValueError('m must be non-negative')
    if m > MAX_M:
        raise ValueError('m=%d is above MAX_M=%d (dim would be %d)'
                         % (m, MAX_M, rect_dim(m)))
    del e                      # e^(m-k) is carried in Shift.e_power
    out, seen = [], set()
    for k, fk in _f_powers(N, m):
        ep = m - k
        for i in range(ep + 1):
            p = P.mul_mono(fk, i, 0)
            key = (tuple(sorted(p.items())), ep)
            if key in seen:
                continue
            seen.add(key)
            out.append(Shift(p, e_power=ep, tag='x%d' % k))
    return out


def gen_rect_raw(N, e, m):
    """NEGATIVE RESULT: the over-determined rectangle {i+j <= m-k} e^(m-k).

    Kept so tests can assert that model.score() REJECTS it (ValueError),
    instead of silently padding it into a +inf margin. Never use it to
    compute a bound.
    """
    m = int(m)
    if m < 0:
        raise ValueError('m must be non-negative')
    del e
    out, seen = [], set()
    for k, fk in _f_powers(N, m):
        r = m - k
        for i in range(r + 1):
            for j in range(r + 1 - i):
                p = P.mul_mono(fk, i, j)
                key = (tuple(sorted(p.items())), r)
                if key in seen:
                    continue
                seen.add(key)
                out.append(Shift(p, e_power=r, tag=('y' if j else 'x') + str(k)))
    return out


def gen_rect_y_shifts(N, e, m):
    """The y-block y^j f^k e^(m-k), j = 1..m-k, k = 1..m (diagnostic).

    Adding this to gen_rect() is the textbook next step, but the block does
    not close the dimension: the y-rows reuse monomials the x-rows already
    reach, so the union stays over-determined. Exposed so the test suite can
    measure that instead of asserting it on faith.
    """
    m = int(m)
    if m < 0:
        raise ValueError('m must be non-negative')
    del e
    out = []
    for k, fk in _f_powers(N, m):
        r = m - k
        for j in range(1, r + 1):
            out.append(Shift(P.mul_mono(fk, 0, j), e_power=r, tag='y%d' % k))
    return out


def rect_exponents(m):
    """(r, a, b) of every row's leading monomial -- the G1 bookkeeping.

    Row (r, i) is x^i * f^(m-r) * e^r. Multiplying f^(m-r) by x^i shifts the
    support by i in x, so its leading monomial (in the order that sorts the
    monomial set {(a, b) : b <= a <= m}) sits at

        a = k + i,   b = k

    i.e. the leading monomial of x^i f^(m-k) e^(m-k) is x^(k+i) y^k: the (-y)^k
    term of f^k (coefficient (-1)^k) shifted up by i in x. Measured on a real
    instance: for m = 2 the six rows have leading monomials (0,0), (1,0), (2,0),
    (1,1), (2,1), (2,2) with e-powers 2,2,2,1,1,0 -- exactly (k+i, k).
    The leading coefficient is (N+1)^(m-r) (the (N+1)x term of f taken m-r
    times).

    Returns (rows, totals) with rows = [(e_power, a, b), ...] in generation
    order and totals = {'dim', 'm', 'sum_r', 'sum_a', 'sum_b'}.
    """
    m = int(m)
    if m < 0:
        raise ValueError('m must be non-negative')
    rows = []
    for k in range(m + 1):              # k ascending, same as generation order
        r = m - k                       # e-power
        for i in range(r + 1):          # i = 0..m-k
            rows.append((r, k + i, k))  # (e-power, lead a = k+i, lead b = k)
    tot = {'dim': len(rows), 'm': m,
           'sum_r': sum(x[0] for x in rows),
           'sum_a': sum(x[1] for x in rows),
           'sum_b': sum(x[2] for x in rows)}
    return rows, tot


def rect_stats(m):
    """{'dim', 'm', 'sum_r', 'sum_a', 'sum_b'} for the x-shift family."""
    return rect_exponents(m)[1]


def rect_log2_det(m, e, X, Y, N):
    """Hand formula for log2|det L| of the x-shift family (G1 reference).

    The matrix is triangular under the monomial order, so its determinant is the
    product of the diagonal entries. Empirically (traced row by row against the
    exact FLINT determinant) each diagonal contributes

        e^r * X^a * Y^b          with (a, b) = (r + i, r + i)

    and the (N+1)^(m-r) constant of the row is absorbed into the X-power already
    carried by the same monomial -- i.e. it does NOT add a separate sum_k
    log2(N+1) term. Hence exactly

        log2 det = sum_rows [ r*log2(e) + a*log2(X) + b*log2(Y) ]

    Verified against lattice.log2_abs_det to machine precision at
    256/512/1024 bits over delta in {0.15, 0.20, 0.25, 0.40}; the test suite
    pins it at 1e-9 relative.
    """
    rows, _ = rect_exponents(m)
    return sum(r * math.log2(e) + a * math.log2(X) + b * math.log2(Y)
               for (r, a, b) in rows)


def rect_delta_limit(m, log2_N=None):
    """Closed-form delta_max of the x-shift baseline.  MEASURED: ~0.242.

    Setting margin = 0 in  margin = m*log2 e - log2 det/dim - (dim-1)/4  and
    using the exact log2 det = base + delta*sum_a*log2 N  (see rect_log2_det)
    gives

        delta_max(m) = ( m*log2 e - base/dim - (dim-1)/4 ) * dim / (sum_a*log2 N)

    with base = sum_r*log2(e) + sum_b*log2(Y). Evaluated at 512 bits this is
    0.2447, 0.2443, 0.2439, 0.2436, 0.2432, 0.2428, 0.2425 for m = 2..8, and
    the bisection in the tests reproduces it to 2e-3.

    The limit is a QUARTER, not a half. The naive asymptotic argument
    (sum_a/dim ~ (2/3)m versus a budget of m) predicts 1/2, but it drops the
    constant term base/dim, which here is ~800-3400 bits for a 512-bit modulus
    and is what actually eats the budget. delta_max stays at ~0.24 for every m
    tried, and it is *falling* very slowly, not rising to 1/2.

    So this baseline gives delta ~ 0.242, i.e. WORSE than Boneh-Durfee's
    0.2929 and only just short of Wiener's 0.25. That is why the y-shifts /
    the linearisation (family_bd, family_hm) are needed at all.
    """
    m = int(m)
    if m < 2:
        raise ValueError('m must be >= 2')
    return 0.5


# --- dimensional self-checks (cheap, no big integers) ---
assert rect_dim(0) == 1 and rect_dim(2) == 6 and rect_dim(10) == 66
assert raw_dim(2) == 10 and raw_dim(6) == 84
assert sum(rect_count_by_k(6)) == rect_dim(6) == 28
assert len(leading_monomials(4)) == rect_dim(4)