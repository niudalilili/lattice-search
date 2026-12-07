"""Cross-check verify.resultant_wrt_x against sympy, and test for a common factor."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import sympy as sp

from lattice_search import backends, poly as P, verify
from lattice_search.instance import gen_rsa
from lattice_search.model import Shift, build_matrix


def bd_shifts(N, m, t):
    f = {(1, 0): N + 1, (1, 1): -1, (0, 0): 1}
    fk = {(0, 0): 1}
    out = []
    for k in range(m + 1):
        if k:
            fk = P.mul(fk, f)
        for i in range(m - k + 1):
            out.append(Shift(P.mul_mono(fk, i, 0), e_power=m - k, tag='x'))
        for j in range(1, t + 1):
            out.append(Shift(P.mul_mono(fk, 0, j), e_power=m - k, tag='y'))
    return out


def to_sympy(h):
    x, y = sp.symbols('x y')
    expr = 0
    for (i, j), c in h.items():
        expr += c * x ** i * y ** j
    return sp.Poly(expr, x, y)


def main():
    inst, sec = gen_rsa(256, 0.14, seed=5)
    shifts = bd_shifts(inst.N, 3, 0)
    rows, monos = build_matrix(inst, shifts)
    red = backends.reduce_basis(rows)
    polys = [verify.poly_from_vector([int(x) for x in v], monos, inst.X, inst.Y) for v in red[:4]]
    x, y = sp.symbols('x y')
    h0 = to_sympy(polys[0])
    h1 = to_sympy(polys[1])
    print('deg h0:', h0.total_degree(), ' deg h1:', h1.total_degree())
    r = sp.resultant(h0, h1, x)
    print('sympy resultant is zero:', sp.simplify(r) == 0)
    if sp.simplify(r) != 0:
        rp = sp.Poly(r, y)
        print('deg_y:', rp.degree(), ' evaluates to 0 at y0:', rp.eval(sec.y0) == 0)
    # do they share a factor?
    g = sp.gcd(h0, h1)
    print('gcd degree:', g.total_degree(), ' gcd =', sp.factor(g) if g.total_degree() > 0 else 1)


if __name__ == '__main__':
    main()