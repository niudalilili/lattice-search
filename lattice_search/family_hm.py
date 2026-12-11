"""Herrmann-May-style shift families, split into auditable variants.

History: the old module described ``T = 1 + xy`` but built ``T = 1 + y``. The
tests reused the same generator, so they could not detect the mismatch. Both
objects are now explicit:

* ``hm_xy_expanded``  -- T = 1 + xy, expanded in (x, y);
* ``hm_legacy_1plusy`` -- the old T = 1 + y control, kept only for regression;
* ``hm_uxy_unravelled`` -- a separate three-variable representation in
  :mod:`lattice_search.hm_unravelled`.

None of these is claimed to be a literature reproduction (L3). A family is
called HM only when its row set is aligned with the paper/reference
implementation and survives the evidence gates in ``docs/CLAIMS.md``.
"""
from __future__ import annotations

from . import poly as P
from .bound import rsa_key_poly
from .model import Shift
from .shift import register

__all__ = [
    "gen_expanded", "gen_legacy_1plusy", "gen_rectangle",
    "row_set", "counts", "T_EXPANDED", "T_LEGACY",
]

T_EXPANDED = {(0, 0): 1, (1, 1): 1}   # 1 + xy
T_LEGACY = {(0, 0): 1, (0, 1): 1}     # 1 + y, the historical mismatch


def row_set(m):
    """(k, i, j) triples of the triangle i + j <= m - k."""
    return [(k, i, j) for k in range(m + 1)
            for i in range(m - k + 1) for j in range(m - k + 1 - i)]


def _rows(N, m, t_poly, rectangle=False):
    f = rsa_key_poly(N)
    base = P.mul(f, t_poly)
    powers = [{(0, 0): 1}]
    for _k in range(1, m + 1):
        powers.append(P.mul(powers[-1], base))
    out = []
    for k in range(m + 1):
        pe = m - k
        if rectangle:
            ij = [(i, j) for i in range(m - k + 1) for j in range(m - k + 1)]
        else:
            ij = [(i, j) for i in range(m - k + 1)
                  for j in range(m - k + 1 - i)]
        for i, j in ij:
            out.append(Shift(P.mul_mono(powers[k], i, j), pe, "fT"))
    return out


@register("hm_xy_expanded")
def gen_expanded(N, e, m, t=0, delta=None, **_):
    """Rows (f*(1+xy))^k x^i y^j e^(m-k) over i+j <= m-k."""
    return _rows(N, m, T_EXPANDED)


@register("hm_legacy_1plusy")
def gen_legacy_1plusy(N, e, m, t=0, delta=None, **_):
    """Historical control with T = 1+y. Not the documented HM construction."""
    return _rows(N, m, T_LEGACY)


def gen_rectangle(N, e, m, t=0, delta=None, **_):
    """Expanded variant over the full rectangle 0 <= i,j <= m-k."""
    return _rows(N, m, T_EXPANDED, rectangle=True)


def counts(m, rectangle=False):
    """Measured (rows, columns) for N=101; not a symbolic closed form."""
    shifts = _rows(101, m, T_EXPANDED, rectangle=rectangle)
    monos = {mono for s in shifts for mono in s.poly}
    return len(shifts), len(monos)


# Backwards-compatible symbol for old callers. It now means the corrected
# T = 1 + xy object, not the historical 1+y implementation.
gen = gen_expanded

# ``unravelled`` is retained only as a deprecated registry alias for the old
# control so old forks do not silently load a different object. New code must
# use hm_xy_expanded. The genuine three-variable implementation lives in
# hm_unravelled.py and is not registered because model.Shift is bivariate.
register("unravelled")(gen_legacy_1plusy)
