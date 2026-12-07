"""RSA small exponent: the Boneh-Durfee polynomial and its known bounds."""
from . import poly as P
from .lattice import SuccessCondition, build_matrix, log2_abs_det

__all__ = ['rsa_key_poly', 'bd_shifts', 'evaluate_theta', 'WIENER_BOUND', 'BD_BOUND']

WIENER_BOUND = 0.25          # d < N^0.25
BD_BOUND = 1 - 2 ** -0.5     # d < N^0.292  (Boneh-Durfee 1999)


def rsa_key_poly(N):
    """f(x, y) = x*(N + 1 - y) + 1, root (k, p+q) modulo e.

    With y0 = p+q we get N+1-y0 = phi, hence f(k, y0) = k*phi + 1 = e*d == 0 (mod e).
    With y0 = p+q-1 instead, f(k, y0) = e*d + k == k (mod e) and nothing vanishes.
    """
    return {(1, 0): N + 1, (1, 1): -1, (0, 0): 1}


def bd_shifts(N, m, t):
    """Classic Boneh-Durfee shift family (before the sublattice trick).

    g_{i,j} = x^i * y^j * f^k * e^(m-k), with the (i, j) rectangle of [4, Sec.4].
    Returned as integer polynomials; the e-powers are folded in by the caller via
    a multiplicative factor so the lattice stays integral.
    """
    f = rsa_key_poly(N)
    shifts = []
    for k in range(m + 1):
        fk = P.pow(f, k)
        for i in range(m - k + 1):
            for j in range(m - k + 1):
                if i + j > m - k:
                    continue
                shifts.append((P.mul_mono(fk, i, j), m - k))
    return shifts


def evaluate_theta(N, e, m, t, delta, X_of=None, Y_of=None):
    """Build the lattice for a given (delta, m, t) and report the HH margin."""
    X = X_of(delta, N) if X_of else int(N ** delta)
    Y = Y_of(N, delta) if Y_of else int(N ** 0.5)
    rows = []
    monos = None
    for p, epow in bd_shifts(N, m, t):
        M, monos = build_matrix([p], X, Y)
        rows.append([c * (e ** epow) for c in M[0]])
    log2_det = log2_abs_det(rows)
    return SuccessCondition(len(rows), log2_det, e.bit_length(), m)