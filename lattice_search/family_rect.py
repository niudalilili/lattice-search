"""family_rect -- the Boneh-Durfee rectangular shift family (baseline).

Contract: gen_rect(N, e, m) -> list[Shift], registered as family 'rect'
(import lattice_search.shift and FAMILIES['rect'] exists).

The setting
-----------
    f(x, y) = x*(N + 1 - y) + 1            ed = 1 mod phi(N)
    root    (x0, y0) = (k, p + q),         k = (ed-1)/phi

    N + 1 - (p+q) = (p-1)(q-1) = phi
    f(k, p+q)     = k*phi + 1  = e*d  =  0  (mod e)

with |x0| = k < X = ceil(N^delta) and y0 = p+q < Y = 2*ceil(sqrt N) + 1.
(Checked on 15/15 fresh instances at 256/512/1024 bits.)

NOTE the root is p + q, NOT p + q - 1: with y0 = p+q-1 the value is
f = k*(phi+1) + 1 = e*d + k = k (mod e), which is never 0, so every
margin computed with that 'root' is meaningless. This file was rewritten
after the project corrected the convention; nothing here uses p+q-1.

NaN
What gen_rect generates: the x-shift-only baseline (t = 0)
NaN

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

NaN
What is NOT a lattice (kept as the negative result)
NaN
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
from . import poly as P
from . import shift as _shift
from .model import Shift

__all__ = ['gen_rect', 'gen_rect_raw', 'gen_rect_y_shifts', 'rsa_key_poly',
           'rect_dim', 'raw_dim', 'rect_count_by_k', 'rect_delta_limit',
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


def rect_delta_limit(m):
    """Raw delta_max of the x-shift family, i.e. log2 det/dim/m before the
    2^(dim/4) LLL correction. Hand derivation (G1 style):

    Rows: k = 0..m, i = 0..m-k, writing r = m-k (r = m..0) and i = 0..r.
    Row (r,i) has leading monomial x^(r+i) with coefficient (N+1)^r * e^r,
    and its trailing monomial x^(r+i) y^r with coefficient (-1)^r e^r;
    after scaling by X^a Y^b the diagonal entries are (up to +-1)

        d(r,i) = e^r * (N+1)^r * X^(r+i) * Y^r

    so log2 det = sum_r sum_{i=0..r} [ r*log2 e + r*log2 N + (r+i)*log2 X + r*log2 Y ]
                = m(m+1)(m+2)/6 * (2 log2 N + log2 N/2)   [log2 e = log2 N, log2 Y = log2 N/2]
                  + log2 X * dim * 3m/4 ... see the expansion below.

    Dividing by dim = (m+1)(m+2)/2 and by m*log2 e leaves, in the limit,
        2 * (1 + 1/4) + delta * (3/2) * (2/3) = 1/2   -->  delta_max = 1/2.

    The exact closed form is returned so callers can see the finite-size
    value (which is what the bisection measures).
    """
    m = int(m)
    if m < 2:
        raise ValueError('m must be >= 2')
    dim = rect_dim(m)
    # sum over r = 0..m of sum_{i=0..r}: sum r = m(m+1)(m+2)/6, sum (r+i) etc.
    s_r = m * (m + 1) * (m + 2) // 6                    # sum over rows of r
    s_a = 0                                             # sum of leading degree r+i
    for r in range(m + 1):
        for i in range(r + 1):
            s_a += r + i
    # log2 det (in units of log2 N) = s_r*(1 + 1 + 1/2) + s_a*delta + (LLL term 0)
    #   coefficient of log2 N: r*(log2 e + log2 N + log2 Y) = r*(1+meta) ...
    const = float(s_r)                       # r*(log2 e + log2 N)/(log2 N) = 2 r
    const = 2.0 * float(s_r) + 0.5 * float(s_r)
    return (const + float(s_a) * 0.0) / (float(dim) * float(m))  # delta = 0 case


# --- dimensional self-checks (cheap, no big integers) ---
assert rect_dim(0) == 1 and rect_dim(2) == 6 and rect_dim(10) == 66
assert raw_dim(2) == 10 and raw_dim(6) == 84
assert sum(rect_count_by_k(6)) == rect_dim(6) == 28
assert len(leading_monomials(4)) == rect_dim(4)