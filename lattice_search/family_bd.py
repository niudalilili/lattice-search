"""Experimental all-k y-shift families for RSA small-root lattices.

Setting:  f(x, y) = x*(N + 1 - y) + 1 == 0 (mod e)  at (x0, y0) = (k, p + q),
          |x0| <= X = N^delta,   |y0| <= Y = 4*sqrt(N) + 1.

Shifts used by the primary custom family:

    x-shifts:  x^i * f^k * e^(m-k),   k = 0..m,  i = 0..m-k
    y-shifts:  y^j * f^k * e^(m-k),   k = 0..m,  j = 1..t

Row count: (m+1)(m+2)/2 + (m+1)t.

**Naming/status correction (2026-12-11).** This row set is not asserted to be
the published Boneh-Durfee sublattice. Historical names ``bd_sublattice`` and
``bd_published`` suggested a literature identity that was never established.
The descriptive names are ``custom_all_yshift_e`` and
``custom_all_yshift_noe``; old names remain as deprecated aliases.

``bd_std_restricted`` is a separate candidate row set taken from the public
implementation family. It is not L3 until aligned row-by-row with the paper.

The previous "minimal square basis, no legal sublattice" conclusion is
withdrawn: rectangular full-row-rank bases are valid low-rank lattices. Search
them with ``ilp.search_rank_selection`` at a FIXED target rank; margins across
different ranks are not comparable.
"""

from math import log2, isqrt, sqrt

from . import poly as P
from .bound import rsa_key_poly
from .model import Instance, Shift
from .shift import register

__all__ = [
    "BD_BOUND", "BD_DELTA", "gen_bd", "gen_bd_briefed", "gen_bd_plain",
    "gen_bd_dual", "gen_bd_auto", "gen_lin", "bd_dim",
    "t_star", "VARIANT_EVIDENCE", "gen_bd_std_restricted",
    "sublattice_matrix", "sublattice_rate",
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
    """Primary custom family: BOTH blocks carry e^(m-k).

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
    """Historical no-e control (deprecated name).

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
# Explicitly named, non-overclaiming aliases
# ---------------------------------------------------------------------------

@register("custom_all_yshift_e")
def gen_custom_all_yshift_e(N, e, m, t, delta=None):
    """Current custom family: every y-shift k=0..m, both blocks carry e^(m-k).

    This is NOT asserted to be the published Boneh-Durfee row set. It is the
    family the 0.267 observations were measured on, now named descriptively.
    """
    return _build(N, m, t, x_e=True, y_e=True)


@register("custom_all_yshift_noe")
def gen_custom_all_yshift_noe(N, e, m, t, delta=None):
    """Negative control: y rows carry no e power."""
    return _build(N, m, t, x_e=True, y_e=False)


@register("bd_std_restricted")
def gen_bd_std_restricted(N, e, m, t, delta=None):
    """Candidate standard-BD row set with the restricted y-shift threshold.

        x: x^i f^k e^(m-k),              k=0..m, i=0..m-k
        y: y^j f^k e^(m-k),              j=1..t, k=floor(m/t)*j..m

    This formula is taken from the public BD implementation family, not from
    this repository's analytic pivot model. It remains a candidate until its
    row set is aligned row-by-row with the paper/reference implementation
    (CLAIMS.md: not yet L3).
    """
    if m < 0 or t < 1:
        raise ValueError("bd_std_restricted needs m >= 0 and t >= 1")
    f = rsa_key_poly(N)
    out = []
    for k in range(m + 1):
        fk = P.pow(f, k)
        pe = m - k
        for i in range(m - k + 1):
            out.append(Shift(P.mul_mono(fk, i, 0), pe, "x"))
    step = m // t
    for j in range(1, t + 1):
        for k in range(step * j, m + 1):
            pe = m - k
            out.append(Shift(P.mul_mono(P.pow(f, k), 0, j), pe, "y"))
    return out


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