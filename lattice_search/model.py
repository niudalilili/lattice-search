"""Shared types + the single entry point that turns a shift family into a lattice.

Every family module returns list[Shift]; everything downstream (scoring, LLL,
verification) consumes only that. Keeping this contract narrow is what lets the
family implementations be developed independently.
"""
from dataclasses import dataclass
from math import log2

from . import bound as _bound
from .lattice import log2_abs_det

Mono = tuple[int, int]
Poly = dict[Mono, int]

__all__ = ['Shift', 'Instance', 'Score', 'build_matrix', 'score', 'check']


@dataclass(frozen=True)
class Shift:
    """One row of the lattice: poly(x, y) * e**e_power."""
    poly: Poly
    e_power: int = 0
    tag: str = ''          # 'x' | 'y' | 'f' | '' -- used by the determinant analysis


@dataclass(frozen=True)
class Instance:
    """An RSA instance plus the root bounds X, Y for f(x,y)=x(N+1-y)+1.

    The root is (x0, y0) = (k, p+q); X bounds k, Y bounds p+q. See InstanceSecret.
    """
    N: int
    e: int
    delta: float
    X: int
    Y: int

    @property
    def log2_N(self) -> float:
        return log2(self.N)

    @property
    def log2_e(self) -> float:
        return log2(self.e)


@dataclass(frozen=True)
class Score:
    dim: int
    log2_det: float
    margin: float
    ok: bool

    def __str__(self) -> str:
        flag = 'OK' if self.ok else 'NO'
        return f'Score(dim={self.dim}, margin={self.margin:+.2f} bits, {flag})'


def build_matrix(instance: Instance, shifts):
    """Integer matrix whose rows are the scaled shifts.

    Row r, column of monomial x^i y^j:  coeff * X^i * Y^j * e^e_power.
    A root (x0, y0) with |x0| < X, |y0| < Y then maps to a short integer vector.
    """
    monos = sorted({m for s in shifts for m in s.poly})
    idx = {m: i for i, m in enumerate(monos)}
    cache = {}
    rows = []
    for s in shifts:
        ep = cache.get(s.e_power)
        if ep is None:
            ep = cache[s.e_power] = pow(instance.e, s.e_power)
        row = [0] * len(monos)
        for (i, j), c in s.poly.items():
            row[idx[(i, j)]] = c * (instance.X ** i) * (instance.Y ** j) * ep
        rows.append(row)
    return rows, monos


def score(instance: Instance, shifts, m=None) -> Score:
    """Howgrave-Graham margin for this family on this instance.

    Raises ValueError when the shift set is not square: that means the family is
    not a lattice basis (the classic mistake is taking every x^i y^j f^k with
    i + j <= m - k, which gives (m+1)(m+2)(m+3)/6 rows but only (m+1)^2 columns).
    """
    rows, monos = build_matrix(instance, shifts)
    dim = len(rows)
    if dim != len(monos):
        raise ValueError(
            f'shift family is not a lattice basis: {dim} rows vs {len(monos)} monomials; '
            'the shift set is over-determined (see notes/papers/bd1999.md section 8)')
    if m is None:
        m = max((s.e_power for s in shifts), default=0)
    log2_det = log2_abs_det(rows)
    if log2_det == float('-inf'):
        # A singular square family is worse than a bad one: det = 0 makes
        # margin = +inf, which reads as 'guaranteed to work'. family_lin hits
        # exactly this once u = xy-1 is expanded back into (x, y).
        raise ValueError(
            f'shift family is singular: {dim}x{dim} matrix has det 0, so no margin exists; '
            'either the rows are dependent or the monomial basis is wrong for this family')
    cond = _bound.SuccessCondition(dim, log2_det, instance.log2_e, m)
    return Score(dim, cond.log2_det, cond.margin, cond.ok)


def check(instance: Instance, shifts, expect=None) -> Score:
    """score() plus an assertion helper used by the family tests."""
    s = score(instance, shifts)
    if expect is not None and s.ok != expect:
        raise AssertionError(f'expected ok={expect}, got {s}')
    return s