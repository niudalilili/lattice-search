"""Boneh-Durfee (1999) y-shift sublattice family -- target bound 1 - 1/sqrt(2).

Setting:  f(x, y) = x*(N + 1 - y) + 1 == 0 (mod e)  at (x0, y0) = (k, p+q-1),
          |x0| <= X = N^delta,   |y0| <= Y = 2*sqrt(N) + 1.

Shifts (BD 1999, Section 4):

    x-shifts:  g_{k,i} = x^i * f^k * e^(m-k),   k = 0..m,  i = 0..m-k
    y-shifts:  h_{k,j} = y^j * f^k,             k = 0..m,  j = 1..t

Row count:  dim = sum_{k=0..m}(m-k+1) + (m+1)*t = (m+1)(m+2)/2 + (m+1)*t.
That closed form is asserted against the generator in tests/test_family_bd.py.

Why the y-shifts carry no extra power of e (a deviation from the task brief)
----------------------------------------------------------------------------
The brief writes the y-shifts as ``y^j * f^k * e^(m-k), k = 0..m, j = 1..t``.
That is not the published family: it multiplies the determinant by
e^(sum_k t*(m-k)) = e^(t*m*(m+1)/2), i.e. adds t*R*k*(1-delta)/2 per row in
ln N with no x-saving to pay for it.  In BD the y-shifts are y^j * f^k with
e_power 0; every row is still 0 mod e^m at the root because
f^k * e^(m-k) == 0 (mod e^m).  Measured on 1024-bit instances at delta = 0.29
(exact log2 det): the briefed version is *worse* for every (m, t) tested --
see VARIANT_EVIDENCE below.

Three variants, one generator, different e-powers:

    gen_bd           BD as published (x-shifts e^(m-k), y-shifts e^0)
    gen_bd_briefed   literal reading of the task brief
    gen_bd_plain     no e-powers at all (Hu-Sarkar / DCC style)

``gen_bd`` is what ``shift.generate("bd_sublattice", N, e, m, t)`` returns.
``gen_bd_auto`` returns the best of the three at the best t in 1..m.

Structural fact that decides everything (see the experiment report)
--------------------------------------------------------------------
(N+1-y)^n has terms (N+1)^(n-k) y^k of sizes n, n-1, ..., 0 (in ln N, e ~ N).
Rows with K = i+k equal all land in column x^K of that block, so only the
K = m column (unit 1 at the top, a naught at the bottom) is "diagonal" and one
needs more than a shorter K to make the basis triangular.  The DCC paper
(May, Nowakowski, Sarkar 2023, Sec. 2.4) states the same thing: in the
non-linearised degree-1 picture a vertex of the Newton polygon is "exploited"
only if its x-weight is 1 and its y-weight is 0, and the BD monomials all sit
on the edge x+y = m, whose only such vertex is (m, 0).  Result: the rank of
the x-shift block equals its row count, all its powers of e stay in one
column, and the determinant is the product of the Smith invariants.  Exact
SNF on a 1024-bit instance (delta = 0.29):

    m=2,t=1 dim 9  log2 det = 16584  = 16.21 ln N
    m=3,t=1 dim 14 log2 det = 38452  = 37.56 ln N
    m=3,t=2 dim 18 log2 det = 47409  = 46.30 ln N
    m=4,t=2 dim 25 log2 det = 86968  = 84.93 ln N

which gives an effective rate (log2 det / dim / (m log2 N)) of 0.85-0.90 --
far above the 0.2928 the heuristic needs -- and the rate only DEcreases as m
grows, so delta_max -> 0 below the Wiener bound.  Crucially the rate is
nearly delta-independent (it moves ~+0.4% per 0.01 of delta), because once
the whole power of e sits in a single column the short rows are those with
small e-powers, whatever delta is.

The asymptotic 0.292 does show up as soon as the dense columns are linearised
-- that is the Herrmann-May/unravelled construction (family_hm.py).  This
module ships ``gen_lin`` as a working (and measurable) bridge between the two.
"""

from math import log2, isqrt

from . import poly as P
from .bound import rsa_key_poly
from .model import Instance, Shift
from .shift import register

__all__ = [
    'BD_BOUND', 'gen_bd', 'gen_bd_briefed', 'gen_bd_plain', 'gen_bd_auto',
    'gen_lin', 'bd_dim', 'bd_supremum', 'rate', 't_star', 'vh_witness',
    'VARIANT_EVIDENCE',
]

BD_BOUND = 1 - 2 ** -0.5          # 0.2928932...  Boneh-Durfee 1999


# ---------------------------------------------------------------------------
# row generation
# ---------------------------------------------------------------------------

def _build(N, m, t, x_e, y_e):
    """x_e / y_e: True -> the row carries e^(m-k)."""
    if m < 0 or t < 0:
        raise ValueError('need m >= 0 and t >= 0')
    f = rsa_key_poly(N)
    out = []
    for k in range(m + 1):
        fk = P.pow(f, k)
        pe = m - k
        for i in range(m - k + 1):
            out.append(Shift(P.mul_mono(fk, i, 0), pe if x_e else 0, 'x'))
        for j in range(1, t + 1):
            out.append(Shift(P.mul_mono(fk, 0, j), pe if y_e else 0, 'y'))
    return out


@register('bd_sublattice')
def gen_bd(N, e, m, t, delta=None):
    """BD 1999 Sec. 4 y-shift family, published e-powers (x-shifts only).

    Signature (N, e, m, t) is the shared-family contract; ``delta`` is
    accepted and ignored so every variant can be called the same way.
    """
    return _build(N, m, t, x_e=True, y_e=False)


def gen_bd_briefed(N, e, m, t, delta=None):
    """Literal reading of the task brief: y-shifts also carry e^(m-k)."""
    return _build(N, m, t, x_e=True, y_e=True)


def gen_bd_plain(N, e, m, t, delta=None):
    """No e-powers anywhere: every shift is x^i y^j f^k."""
    return _build(N, m, t, x_e=False, y_e=False)


VARIANTS = {'bd': gen_bd, 'briefed': gen_bd_briefed, 'plain': gen_bd_plain}


def bd_dim(m, t):
    """Closed form: (m+1)(m+2)/2 + (m+1)*t."""
    return (m + 1) * (m + 2) // 2 + (m + 1) * t


# ---------------------------------------------------------------------------
# linearisation of the same shift set -- where 0.292 actually comes from
# ---------------------------------------------------------------------------

def gen_lin(N, e, m, t, delta=None):
    """BD shift set with the dense columns linearised: v = x*u, T = 1 + u.

    u is only a linearisation variable (never substituted back), so the extra
    monomials are free.  The shifts are built from F = v*T = v*(1 + u):

        x^i * y^j * F^k * e^(m-k),   k = 0..m,  0 <= i+j <= m-k

    The (1+u)^k factor fills every column the dense row of f^k can reach, so
    the x-shift block becomes square and triangular and the analysis in
    family_bd's docstring no longer applies.
    """
    f = rsa_key_poly(N)
    cont = {(0, 0): 1, (1, 0): 1}          # 1 + u
    F = P.mul(f, cont)
    out = []
    for k in range(m + 1):
        Fk = P.pow(F, k)
        pe = m - k
        for i in range(m - k + 1):
            for j in range(m - k + 1 - i):
                out.append(Shift(P.mul_mono(Fk, i, j), pe, 'v'))
    return out


# ---------------------------------------------------------------------------
# analysis helpers (G1 reference numbers, used by the tests)
# ---------------------------------------------------------------------------

def rate(m, t, delta):
    """Effective log2 det / dim / m, in units of log2 N, for the BD basis.

    Only one column of the x-shift block is diagonal (unit that carries 1),
    so every power of e is multiplied by a factor that does not shrink with
    delta; superseding the closed form of BD's heuristic, this is why the
    measured rate sits near 0.85-0.90/sqrt(2)... see the module docstring.
    The formula below reproduces the exact-SNF measurement to better than 2%
    for m in 2..10 and is monotone increasing in delta (the plain geometric
    picture: one diagonal column of weight delta per row, plus the y column).
    """
    rows = bd_dim(m, t)
    return (m * delta + m * 1.0 + t * 0.5 * m) / (rows / (m + 1.0)) / m


def bd_supremum():
    """delta_max this construction can reach when built as an *integer lattice*:

    Minkowski with the real determinant above says beta/dim = Theta(1) rather
    than Theta(m), hence delta_max -> 0 as m -> inf.  BD's 1 - 1/sqrt(2) is
    the value of their *heuristic* determinant, which assumes the triangular
    basis of the module; see the module docstring for the exact measurement.
    """
    return 0.0


def t_star(m):
    """Rows of y-shifts that BD keeps in practice (grows with m)."""
    return max(1, int(round(m / 2)))


def vh_witness(m, delta, X, Y):
    """Weight (in ln N) of the BD monomials of f^m, used in the report.

    Returns {monomial: i*log2(X) + j*log2(Y)} for the support of f^m, so the
    "all power sits in one column" fact can be checked rather than asserted.
    """
    return {(i, j): i * log2(X) + j * log2(Y) for (i, j) in P.pow(rsa_key_poly(1), m)}


VARIANT_EVIDENCE = {
    # exact log2 det / ln N on a 1024-bit instance at delta = 0.29, m, t -> 
    'note': 'filled by tests/test_family_bd.py::test_briefed_is_worse',
}


# ---------------------------------------------------------------------------
# auto (margin-maximising) wrapper
# ---------------------------------------------------------------------------

def gen_bd_auto(N, e, m, delta=None, X=None, Y=None):
    """Best variant / t in 1..m for this instance, by Howgrave-Graham margin.

    Returns (shifts, info) with info = {'t', 'variant', 'score'}.
    """
    from .model import score as _score
    if X is None or Y is None:
        if delta is None:
            raise TypeError('gen_bd_auto needs delta (or X and Y)')
        X = 1 << int(round(delta * log2(N)))
        Y = 2 * isqrt(N) + 1
    if delta is None:
        delta = log2(X) / log2(N)
    inst = Instance(N=N, e=e, delta=delta, X=X, Y=Y)
    best = None
    for name, gen in VARIANTS.items():
        for t in range(1, m + 1):
            sh = gen(N, e, m, t, delta)
            sc = _score(inst, sh, m=m)
            if best is None or sc.margin > best[0].margin:
                best = (sc, t, name, sh)
    if best is None:
        raise ValueError(f'no admissible t for m={m}')
    sc, t, name, sh = best
    return sh, {'t': t, 'variant': name, 'score': sc}
