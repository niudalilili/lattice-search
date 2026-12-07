"""Exact LLL reduction (Fraction Gram-Schmidt).

Small dimensions only (roughly dim <= 60 in pure Python). Production runs must
shell out to fplll/flatter; this reference implementation exists so the repo has
an auditable, dependency-free baseline against which the fast backend is diffed.
"""
from fractions import Fraction

__all__ = ['gram_schmidt', 'lll_reduce', 'det_abs']


def gram_schmidt(B):
    """Return (orthogonal basis, mu coefficients, squared norms) over Fraction."""
    n = len(B)
    if n == 0:
        return [], [], []
    m = len(B[0])
    Bs, mu, norms = [], [[Fraction(0)] * n for _ in range(n)], [Fraction(0)] * n
    for i in range(n):
        v = [Fraction(x) for x in B[i]]
        for j in range(i):
            if norms[j] == 0:
                raise ValueError('linearly dependent rows in basis')
            num = sum(Fraction(B[i][k]) * Bs[j][k] for k in range(m))
            mu[i][j] = num / norms[j]
            v = [v[k] - mu[i][j] * Bs[j][k] for k in range(m)]
        Bs.append(v)
        norms[i] = sum(x * x for x in v)
    return Bs, mu, norms


def lll_reduce(B, delta=Fraction(3, 4), max_loops=200000):
    """Lovasz-reduce an integer basis. Returns a new list of integer rows."""
    B = [[int(x) for x in row] for row in B]
    n = len(B)
    if n <= 1:
        return B
    Bs, mu, norms = gram_schmidt(B)
    k, loops = 1, 0
    while k < n:
        loops += 1
        if loops > max_loops:
            raise RuntimeError('LLL did not converge (delta too small or dim too large)')
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > Fraction(1, 2):
                q = round(mu[k][j])
                if q:
                    B[k] = [a - q * b for a, b in zip(B[k], B[j])]
                    Bs, mu, norms = gram_schmidt(B)
        if norms[k] >= (delta - mu[k][k - 1] ** 2) * norms[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Bs, mu, norms = gram_schmidt(B)
            k = max(k - 1, 1)
    return B


def det_abs(B):
    """Integer determinant magnitude via fraction-free Bareiss elimination."""
    n = len(B)
    if n == 0:
        return 1
    M = [[int(x) for x in row] for row in B]
    sign, prev = 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for i in range(k + 1, n):
                if M[i][k]:
                    M[k], M[i] = M[i], M[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return abs(sign * M[n - 1][n - 1])