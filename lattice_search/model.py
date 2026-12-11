"""Shared types + the single entry point that turns a shift family into a lattice.

Every family module returns list[Shift]; everything downstream (scoring, LLL,
verification) consumes only that. Keeping this contract narrow is what lets the
family implementations be developed independently.
"""
from dataclasses import dataclass
from math import log2

from . import bound as _bound
from .lattice import analyze_basis

Mono = tuple[int, int]
Poly = dict[Mono, int]

__all__ = [
    'Shift', 'Instance', 'Score', 'build_matrix', 'score', 'score_basis',
    'check', 'RankDeficientBasisError',
]


class RankDeficientBasisError(ValueError):
    """The shift table does not define a full-row-rank lattice."""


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
    rows: int = 0
    cols: int = 0
    rank: int = 0
    det_kind: str = 'det'

    def __str__(self) -> str:
        flag = 'OK' if self.ok else 'NO'
        return (f'Score(dim={self.dim}, {self.rows}x{self.cols}, '
                f'rank={self.rank}, det={self.det_kind}, '
                f'margin={self.margin:+.2f} bits, {flag})')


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
    """Howgrave-Graham margin for a full-row-rank shift table.

    Both conventions are supported:

    * rows == columns: determinant ``|det(M)|``;
    * rows < columns and rows independent: Gram covolume
      ``sqrt(det(M M^T))``.

    Only a rank-deficient table is rejected. A rectangular table is a valid
    low-rank lattice and must not be mislabelled as "not a basis".
    """
    rows, monos = build_matrix(instance, shifts)
    info = analyze_basis(rows)
    if not info.usable:
        raise RankDeficientBasisError(
            f'shift table is rank deficient: {info.rows} rows, '
            f'{info.cols} monomials, rank {info.rank}; no lattice determinant exists')
    if m is None:
        m = max((s.e_power for s in shifts), default=0)
    cond = _bound.SuccessCondition(info.dim, info.log2_det, instance.log2_e, m)
    return Score(cond.dim, cond.log2_det, cond.margin, cond.ok,
                 rows=info.rows, cols=info.cols, rank=info.rank,
                 det_kind=info.det_kind)


def score_basis(instance: Instance, shifts, m=None) -> Score:
    """Explicit alias for :func:`score`; new code should use this name."""
    return score(instance, shifts, m=m)


def check(instance: Instance, shifts, expect=None) -> Score:
    """score() plus an assertion helper used by the family tests."""
    s = score(instance, shifts)
    if expect is not None and s.ok != expect:
        raise AssertionError(f'expected ok={expect}, got {s}')
    return s