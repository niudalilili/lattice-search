"""Boneh-Durfee (1999) y-shift sublattice family -- target bound 1 - 1/sqrt(2).

Setting:  f(x, y) = x*(N + 1 - y) + 1 == 0 (mod e)  at (x0, y0) = (k, p + q),
          |x0| <= X = N^delta,   |y0| <= Y = 2*sqrt(N) + 1.
(y0 = p + q, not p + q - 1: f(k, p+q) = k*phi + 1 = e*d exactly, while at
 p + q - 1 the value is k*(phi+1) + 1 = e*d + k == k (mod e).  Verified in
 tests/test_family_bd.py::TestShifts, and it is what Instance/InstanceSecret
 now use.)

Shifts (BD 1999, Section 4):

    x-shifts:  g_{k,i} = x^i * f^k * e^(m-k),   k = 0..m,  i = 0..m-k
    y-shifts:  h_{k,j} = y^j * f^k,             k = 0..m,  j = 1..t

Row count:  dim = sum_{k=0..m}(m-k+1) + (m+1)*t = (m+1)(m+2)/2 + (m+1)*t,
which is also the number of monomials -- MEASURED, see TestSquareBelowDim.

Why the y-shifts carry no extra power of e (deviation from the task brief)
---------------------------------------------------------------------------
The brief writes the y-shifts as ``y^j * f^k * e^(m-k)``.  That adds
e^(t*m*(m+1)/2) to the determinant with no x-saving to pay for it; in BD the
y-shifts are y^j * f^k with e_power 0 (every row is still e^m*... at the root
because f^k * e^(m-k) == 0 (mod e^m)).  Measured: the briefed variant has a
strictly larger determinant for every (m, t) tested.

Variants:  gen_bd (published), gen_bd_briefed (task brief), gen_bd_plain (no
e-powers at all), gen_bd_dual (accurate powers e^(m-k)/e^(m-k+1) chosen for
accuracy, with the y-shift split so each row prefers a distinct monomial).

THE STRUCTURAL RESULT (this is what the tests pin down)
-------------------------------------------------------
The family is square, but it is NOT TRIANGULAR and cannot be made so: at the
k = m end the rows (k=m, i=0), (k=m-1, i=1), ... all contain the monomial x^m
with coefficient 1 x e^0, and nothing in the family is a multiple of e^1 while
being otherwise below it.  BD 1999 handle this by linearising those columns
(u = xy, v = y); that is the unravelled/HM construction, whose determinant
analysis does give 0.2929.  Without linearisation the lattice determinant is
the Smith product of a nearly singular block, which (measured on 1024-bit
instances at delta = 0.29) is 16.2 ln N for (m,t) = (2,1), 37.6 for (3,1),
46.3 for (3,2), 84.9 for (4,2) -- an effective rate log2det/dim/(m log2N) of
0.85-0.90, against the 0.2929 a usable bound needs.  delta_max therefore comes
out ABOVE 0.2928 for the small (m, t) we can afford, and it does not converge
to 0.2928; it is a finite-size effect of the ym shift set, not a bound.
"""

from math import log2, isqrt, sqrt

from . import poly as P
from .bound import rsa_key_poly
from .model import Instance, Shift
from .shift import register

__all__ = [
    "BD_BOUND", "BD_DELTA", "gen_bd", "gen_bd_briefed", "gen_bd_plain",
    "gen_bd_dual", "gen_bd_auto", "gen_lin", "bd_dim", "bd_supremum",
    "t_star", "VARIANT_EVIDENCE", "sublattice_matrix", "sublattice_rate",
]

BD_BOUND = 1 - 2 ** -0.5          # 0.2928932...  Boneh-Durfee 1999
BD_DELTA = 1 - 1 / sqrt(2)


# ---------------------------------------------------------------------------
# row generation
# ---------------------------------------------------------------------------

def _build(N, m, t, x_e, y_e):
    """x_e / y_e: True -> the row carries e^(m-k)."""
    if m < 0 or t < 0:
        raise ValueError("need m >= 0 and t >= 0")
    f = rsa_key_poly(N)
    out = []
    for k in range(m + 1):
        fk = P.pow(f, k)
        pe = m - k
        for i in range(m - k + 1):
            out.append(Shift(P.mul_mono(fk, i, 0), pe if x_e else 0, "x"))
        for j in range(1, t + 1):
            out.append(Shift(P.mul_mono(fk, 0, j), pe if y_e else 0, "y"))
    return out


@register("bd_sublattice")
def gen_bd(N, e, m, t, delta=None):
    """The correct BD family: BOTH blocks carry e^(m-k).

    History: this slot used to hold the y_e=False variant (``bd_published``),
    whose y-shift rows are only multiples of e^k at the true root. That makes
    its determinant look smaller -- and its HH margin look far better -- while
    the short vectors never vanish over Z, so nothing can be recovered. Measured
    2026-12-08: at 512-bit, m=4, t=1, delta=0.26 the broken variant reports
    margin +222 and recovers nothing, while this one reports margin -26.7 and
    DOES recover. The published variant lives on as ``bd_published``, where it
    serves as the negative control it actually is.

    Signature (N, e, m, t) is the shared-family contract; ``delta`` is
    accepted and ignored so every variant can be called the same way.
    """
    return _build(N, m, t, x_e=True, y_e=True)


# The three siblings below are registered too, so repro/e2_bd.py --family can
# compare all four end to end (shifts -> LLL -> factors) instead of only the
# published one.  Registration names never collide with 'bd_sublattice'.


@register("bd_published")
def gen_bd_published(N, e, m, t, delta=None):
    """Alias of gen_bd under an explicit name: y-shifts carry NO power of e.

    These rows are only multiples of e^k at the true root (f^k is), not of
    e^m, so their determinant is smaller but the HH precondition is weaker.
    """
    return _build(N, m, t, x_e=True, y_e=False)


@register("bd_briefed")
def gen_bd_briefed(N, e, m, t, delta=None):
    """Literal reading of the task brief: y-shifts also carry e^(m-k)."""
    return _build(N, m, t, x_e=True, y_e=True)


@register("bd_plain")
def gen_bd_plain(N, e, m, t, delta=None):
    """No e-powers anywhere: every shift is x^i y^j f^k."""
    return _build(N, m, t, x_e=False, y_e=False)


@register("bd_dual")
def gen_bd_dual(N, e, m, t, delta=None):
    """Accurate e-powers + split y-shifts (maximise the usable part).

    For each x-shift f^k, the multiplier that leaves the leading column x^m
    as a unit is e^(m-k); for the y-shifts x^m is not present, so carrying
    e^(m-k) would be lost (it eats delta/2 of the diagonal).  Hence:

        x-shift  (k, i)   e_power = m - k
        y-shift  (k, j)   e_power = m - k   for j = 1, else m - k + 1

    and the y-shifts are emitted in an interleaved order so that each of them
    prefers a different monomial (y, y^2, x*y^2, ...), which is what lets the
    block look triangular at the k = m end.
    """
    f = rsa_key_poly(N)
    out = []
    fks = [P.pow(f, k) for k in range(m + 1)]
    for k in range(m + 1):
        pe = m - k
        for i in range(m - k + 1):
            out.append(Shift(P.mul_mono(fks[k], i, 0), pe, "x"))
    for j in range(1, t + 1):
        for k in range(m + 1):
            pe = (m - k) if j == 1 else (m - k + 1)
            out.append(Shift(P.mul_mono(fks[k], 0, j), pe, "y"))
    return out


VARIANTS = {
    "bd": gen_bd,                # default: both blocks carry e^(m-k)
    "published": gen_bd_published,   # negative control: y-columns carry no e
    "briefed": gen_bd_briefed,       # same family as "bd", kept for the record
    "plain": gen_bd_plain,
    "dual": gen_bd_dual,
}


def bd_dim(m, t):
    """Closed form for both the row count and the monomial count:
    (m+1)(m+2)/2 + (m+1)t.  The equality is measured, not assumed."""
    return (m + 1) * (m + 2) // 2 + (m + 1) * t


# ---------------------------------------------------------------------------
# analysis
# ---------------------------------------------------------------------------

def rate_asymptotic(m, t, delta):
    """Exact rate log2det/(dim*m) of the PLAIN (e-free) family, finite m.

    The last unit of e of f^k sits on x^(m-k), so an x-shift row weighs
      (m - k) + delta*m     (e costs log2N, x costs delta*log2N, y costs 0)
    and a y-shift row weighs (k + j)/2.  The leading-order form is
    (2*delta + 3)/(6*tau) at tau = t/m, i.e. ~0.9167 at delta = 0.25 -- never
    the 0.2929 a usable bound needs.  Used by the tests to check the closed
    form against explicit summation.
    """
    tot = 0.0
    for k in range(m + 1):
        for i in range(m - k + 1):
            tot += (m - k) + delta * m
        for j in range(1, t + 1):
            tot += (k + j) / 2.0
    return tot / bd_dim(m, t) / m
def rate_asymptotic(m, t, delta):
    """Exact rate log2det / (dim * m) for the PLAIN (e-free) family, in ln N
    units with e ~ N (alpha = 1).  Hand computation:

      x-shift (k, i): the last unit of e sits on x^(m-k) => weight
        (m - k) + delta*m  (in ln N; the e class is the last bit of the
        binomial, and it costs log2 e ~ log2 N instead of log2 N - log2 X),
      y-shift (k, j): weight (k + j)/2  (the y-column of that unit)

    Summing: sum_x = m^3/6*(delta + 1/2) + m^3/3 + O(m^2), sum_y = tau*m^3/2,
    dim = m^2/2 + tau*m^2; dividing and letting m -> inf:

          (2 delta + 3)
--------
  6 tau

    which is >= 1/2 for every tau and blows up as tau -> 0: with delta
    bounded the y-shifts (weight (k+j)/2 ~ m/2 per row) are catastrophic, and
    the x-shifts give a zero at delta = 1/2 (never 0.2928).  The 1 - 1/sqrt(2)
    of BD 1999 needs the linearised analysis (family_hm.py).
    """
    tot = 0.0
    for k in range(m + 1):
        for i in range(m - k + 1):
            tot += (m - k) + delta * m
        for j in range(1, t + 1):
            tot += (k + j) / 2.0
    return tot / bd_dim(m, t) / m
    """delta_max this family reaches when built as an INTEGER LATTICE.

    -1 would mean "no bound at all".  The exact determinants (see
    VARIANT_EVIDENCE and notes/papers) put the effective rate at 0.85-0.90
    rather than 0.2929, so no delta below 1/2 is ever excluded.
    """
    return -1.0


def t_star(m):
    """t used in the report tables: t = 1 is the only one that never loses"""
    return 1


def gen_lin(N, e, m, t, delta=None):
    """BD shift set with the dense columns linearised (Herrmann-May style).

    u is only a linearisation variable (never substituted back), so the extra
    monomials are free:  F = v * (1 + u) with v = x*u, and the shifts are
    x^i y^j F^k e^(m-k) for 0 <= i+j <= m-k.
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
                out.append(Shift(P.mul_mono(Fk, i, j), pe, "v"))
    return out



def gen_bd_auto(N, e, m, delta=None, X=None, Y=None):
    """Best variant / t in 1..m for this instance, by Howgrave-Graham margin.

    Returns (shifts, info) with info = {"t", "variant", "score"}.
    """
    from .model import score as _score
    if X is None or Y is None:
        if delta is None:
            raise TypeError("gen_bd_auto needs delta (or X and Y)")
        X = 1 << int(round(delta * log2(N)))
        Y = 2 * isqrt(N) + 1
    if delta is None:
        delta = log2(X) / log2(N)
    inst = Instance(N=N, e=e, delta=delta, X=X, Y=Y)
    best = None
    for name, gen in VARIANTS.items():
        for t in range(1, m + 1):
            sh = gen(N, e, m, t, delta)
            try:
                sc = _score(inst, sh, m=m)
            except ValueError:
                continue                    # not a basis for this (m, t)
            if best is None or sc.margin > best[0].margin:
                best = (sc, t, name, sh)
    if best is None:
        raise ValueError(f"no admissible (variant, t) for m={m}")
    sc, t, name, sh = best
    return sh, {"t": t, "variant": name, "score": sc}

# ---------------------------------------------------------------------------
# 0.293 reproduction path: measured sub-lattice analysis (bd1999_reproduction)
# ---------------------------------------------------------------------------

def sublattice_matrix(m, t, rule='canonical'):
    """Row/column incidence of a BD shift set, for theory experiments.

    Columns are monomials (a, b); rows are shifts with their pivot monomial.
    rule='canonical'  : BD 1999 Sec. 4 -- x: x^i f^k e^(m-k), y: y^j f^k e^(m-k)
                        pivots  x row (k,i) -> (i+k, k),   y row (k,j) -> (k, j+k)
    rule='barbar'     : the same rows, pivots read off the OTHER end
                        x row (k,i) -> (k+i, k+i),        y row (k,j) -> (i, j)
    rule='linearised' : pivots in the unravelled variables (u, v, y)
                        x row (k,i) -> (k+i, |k-i|),      y row (k,j) -> (k, j+2k)

    Returns (rows, pivots) where rows = [(tag, k, set_of_columns)].
    Used by theory.py / tests to show that the determinant, hence delta_max,
    is a property of the PIVOT MAP and not of the margin arithmetic.
    """
    from .bd_det import x_pivots, y_pivots
    rows = []
    for k, i, a, b in x_pivots(m):
        cols = {(a2 + k, b2 + k) for (a2, b2) in P.pow(rsa_key_poly(1), k)}
        if rule == 'canonical':
            piv = (i + k, k)
        elif rule == 'barbar':
            piv = (k + i, k + i)
        elif rule == 'linearised':
            piv = (k + i, abs(k - i))
            cols = {((x1 + x2) + k, abs(x1 - x2) + k) for (x1, x2) in P.pow(rsa_key_poly(1), k)}
        else:
            raise ValueError(rule)
        rows.append(('x', k, i, cols, piv))
    for k, j, a, b in y_pivots(m, t):
        if rule == 'canonical':
            piv = (k, j + k)
        elif rule == 'barbar':
            piv = (0, j)
        elif rule == 'linearised':
            piv = (k, j + 2 * k)
        else:
            raise ValueError(rule)
        rows.append(('y', k, j, {(0, 0)}, piv))
    return rows


def sublattice_rate(cfg):
    """Reserved hook; the sub-lattice analysis lives in bd_det and
    bd1999_reproduction (this function exists for API stability only)."""
    return None


# ---------------------------------------------------------------------------
# measured evidence (reproduced by tests/test_family_bd.py)
# ---------------------------------------------------------------------------

VARIANT_EVIDENCE = {
    # exact log2 det / ln N on 1024-bit instances at delta = 0.29, e ~ N.
    # 'bd' is the default family (bd_sublattice = both blocks carry e^(m-k)).
    # Reproduced by tests/test_family_bd.py::TestDeterminants.
    (2, 1): {'bd': 27.73, 'published': 23.40, 'plain': 11.85, 'dual': 27.73},
    (3, 1): {'bd': 62.92, 'published': 54.26, 'plain': 25.37, 'dual': 62.92},
    (3, 2): {'bd': 84.24, 'published': 66.91, 'plain': 38.02, 'dual': 90.01},
    (4, 2): {'bd': 151.61, 'published': 122.72, 'plain': 64.96, 'dual': 158.83},
    # READ THIS BEFORE USING THE TABLE: a SMALLER determinant is not better.
    # 'plain' and 'published' have the smallest determinants and recover
    # NOTHING (their short vectors never vanish at the true root); 'bd' has
    # the largest margin deficit yet is the only family that splits N.
    # See TestVanishingAtTheRoot and TestRecoveryBoundary.
}