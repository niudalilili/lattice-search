"""partial -- BD attack when the HIGH BITS of the small root are already known.

Why this module exists
----------------------
A naive way to model "we know some of y0" is to shrink instance.Y and rerun the
same attack. That is WRONG and was measured to be wrong: shrinking Y only changes
the lattice scaling while the root itself is untouched, so f(k, p+q) is still 0
mod e and recovery -- which goes through the common-factor route -- keeps working
regardless of Y. It therefore reports success even when the claimed bound does not
contain the root at all (measured: "root_inside=false but recovered=true").

The correct model is a CHANGE OF VARIABLE. If the top `known_bits` bits of y0 are
known, write

    y_known = the known high part of y0
    z0      = y0 - y_known            (the unknown LOW part, small: |z0| <= Z)
    Z       = 2 ** (bits(y0) - known_bits)
    A       = N + 1 - y_known

so that f becomes

    f(x, z) = x*(A - z) + 1

which has the SAME SHAPE as the original polynomial on modulus N with y replaced
by A; only the constant N+1 is replaced by A and the bound Y by Z. Consequently
the analytic determinant formula in bd_det still applies verbatim with
log2_Y = log2(Z); that is what the E8 analytic curve computes.

Recovering the factors from z0:

    y0 = y_known + z0,   p, q are the roots of  T^2 - y0*T + N = 0

and the result is only accepted when p*q == N.
"""
import math

from . import backends, poly as P, verify
from .instance import check_factor
from .lattice import log2_abs_det
from .model import Instance, Shift, build_matrix

__all__ = ["gen_partial", "known_part", "attack_partial", "PartialResult",
           "partial_instance"]


def known_part(y0, known_bits):
    """(y_known, Z) for the top `known_bits` bits of y0.

    Z is the bound on the unknown low part: z0 < 2**(bitlen(y0) - known_bits).
    When known_bits >= bitlen(y0) the root is fully known; Z collapses to 1.
    """
    if known_bits < 0:
        raise ValueError("known_bits must be >= 0")
    shift = max(0, int(y0).bit_length() - int(known_bits))
    y_known = (int(y0) >> shift) << shift
    Z = (1 << shift) if shift else 1
    return y_known, Z


def partial_instance(inst, known_bits, y0=None, X=None):
    """The shifted instance: modulus constant A = N+1-y_known, bound Z.

    `y0` is only needed to compute the known part; production code would receive
    y_known directly. Returns (shifted_instance, y_known, Z).
    """
    if y0 is None:
        raise ValueError("y0 is required to derive the known high part")
    y_known, Z = known_part(y0, known_bits)
    A = inst.N + 1 - y_known
    Xv = inst.X if X is None else int(X)
    # The shifted problem lives on modulus N (same factors); only the constant
    # in f changes, so the Instance keeps N and e and exposes A via .N_shift.
    shifted = Instance(N=inst.N, e=inst.e, delta=inst.delta, X=Xv, Y=Z)
    return shifted, y_known, Z


def gen_partial(A, m, t):
    """BD shift family for f(x, z) = x*(A - z) + 1.

    Identical to the bd family except that the modulus constant is A instead of
    N + 1:  poly = x^i * f^k * e^(m-k) and y^j * f^k * e^(m-k).
    """
    if m < 0 or t < 0:
        raise ValueError("need m >= 0 and t >= 0")
    f = {(1, 0): int(A), (1, 1): -1, (0, 0): 1}
    fk = {(0, 0): 1}
    out = []
    for k in range(m + 1):
        if k:
            fk = P.mul(fk, f)
        for i in range(m - k + 1):
            out.append(Shift(P.mul_mono(fk, i, 0), e_power=m - k, tag="x"))
        for j in range(1, t + 1):
            out.append(Shift(P.mul_mono(fk, 0, j), e_power=m - k, tag="y"))
    return out


class PartialResult(tuple):
    """(factors or None, info dict) -- tuple so callers can unpack naively."""

    def __new__(cls, factors, info):
        obj = super().__new__(cls, (factors, info))
        return obj

    @property
    def factors(self):
        return self[0]

    @property
    def info(self):
        return self[1]


def _factors_from_y0(N, y0):
    """p, q from y0 = p + q: solve T^2 - y0*T + N = 0, accept only if p*q == N."""
    if y0 <= 1:
        return None
    disc = y0 * y0 - 4 * N
    if disc < 0:
        return None
    r = math.isqrt(disc)
    if r * r != disc:
        return None
    if (y0 - r) % 2:
        return None
    p = (y0 - r) // 2
    q = (y0 + r) // 2
    if p > 1 and q > 1 and check_factor(N, p, q):
        return (min(p, q), max(p, q))
    return None


def attack_partial(inst, known_bits, m=4, t=1, y0=None, count=None):
    """Run the partial-information attack; returns PartialResult.

    The root being recovered is z0 = y0 - y_known, and y0 is rebuilt from it.
    Every returned factor has been checked against p*q == N.
    """
    shifted, y_known, Z = partial_instance(inst, known_bits, y0=y0)
    A = inst.N + 1 - y_known
    shifts = gen_partial(A, m, t)
    rows, monos = build_matrix(shifted, shifts)
    info = {"known_bits": known_bits, "z_bits": Z.bit_length() - 1,
            "dim": len(rows), "square": len(rows) == len(monos),
            "y_known": y_known, "A": A, "Z": Z, "factors": None,
            "y0_found": None}
    if len(rows) != len(monos):
        return PartialResult(None, info)
    try:
        info["log2_det"] = log2_abs_det(rows)
    except Exception:
        pass
    red = backends.reduce_basis(rows)
    polys = []
    # Use EVERY reduced row, not just the shortest `count`. Measured: at
    # known_bits=128 the factor only shows up in a pair involving a row beyond
    # the first 8, so a count-limited scan reports failure while the lattice is
    # perfectly good.
    limit = len(red) if count is None else max(int(count), len(red))
    for v in red[:limit]:
        try:
            polys.append(verify.poly_from_vector([int(x) for x in v], monos,
                                                 shifted.X, shifted.Y))
        except ValueError:
            continue
    for a in range(len(polys)):
        for b in range(a + 1, len(polys)):
            coeffs = verify.resultant_wrt_x(polys[a], polys[b])
            if not coeffs:
                continue
            for z0 in verify.integer_roots(coeffs):
                y0_cand = y_known + int(z0)
                found = _factors_from_y0(inst.N, y0_cand)
                if found is not None:
                    info["factors"] = found
                    info["y0_found"] = y0_cand
                    return PartialResult(found, info)
    return PartialResult(None, info)