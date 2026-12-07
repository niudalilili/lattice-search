"""Sparse bivariate integer polynomials: {(i, j): coeff} meaning coeff * x^i * y^j."""

__all__ = ['mul', 'pow', 'add_scaled', 'mul_mono', 'degree', 'total_degree']


def _clean(p):
    return {k: v for k, v in p.items() if v}


def mul(a, b):
    out = {}
    for (i, j), ca in a.items():
        for (k, l), cb in b.items():
            out[(i + k, j + l)] = out.get((i + k, j + l), 0) + ca * cb
    return _clean(out)


def pow(p, n):
    if n < 0:
        raise ValueError('negative exponent')
    out = {(0, 0): 1}
    base = dict(p)
    while n:
        if n & 1:
            out = mul(out, base)
        n >>= 1
        if n:
            base = mul(base, base)
    return out


def add_scaled(p, q, c):
    out = dict(p)
    for k, v in q.items():
        out[k] = out.get(k, 0) + c * v
    return _clean(out)


def mul_mono(p, i, j):
    return _clean({(a + i, b + j): v for (a, b), v in p.items()})


def degree(p):
    if not p:
        return (0, 0)
    return (max(i for i, _ in p), max(j for _, j in p))


def total_degree(p):
    return max((i + j for i, j in p), default=0)