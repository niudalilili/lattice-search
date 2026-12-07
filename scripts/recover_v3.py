"""Recovery v3: Groebner basis of two vanishing polynomials -> univariate in y."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import sympy as sp

from lattice_search import backends, poly as P, verify
from lattice_search.instance import check_factor, gen_rsa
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


def to_expr(h):
    x, y = sp.symbols('x y')
    e = 0
    for (i, j), c in h.items():
        e += c * x ** i * y ** j
    return e


def main():
    inst, sec = gen_rsa(256, 0.14, seed=5)
    shifts = bd_shifts(inst.N, 3, 0)
    rows, monos = build_matrix(inst, shifts)
    red = backends.reduce_basis(rows)
    exprs = []
    for v in red:
        try:
            exprs.append(to_expr(verify.poly_from_vector([int(t) for t in v], monos, inst.X, inst.Y)))
        except Exception:
            continue
    print('polys:', len(exprs))
    x, y = sp.symbols('x y')
    for a in range(min(4, len(exprs))):
        for b in range(a + 1, min(5, len(exprs))):
            G = sp.groebner([exprs[a], exprs[b]], x, y, order='lex')
            univ = [g for g in G.exprs if g.free_symbols <= {y}]
            if not univ:
                continue
            for g in univ:
                if sp.degree(g, y) < 1:
                    continue
                roots = sp.roots(sp.Poly(g, y))
                for r in roots:
                    if not r.is_Integer:
                        continue
                    s = int(r)
                    disc = s * s - 4 * inst.N
                    if disc < 0:
                        continue
                    sq = sp.integer_nthroot(disc, 2)
                    if sq[1]:
                        pp = (s + sq[0]) // 2
                        qq = (s - sq[0]) // 2
                        if check_factor(inst.N, pp, qq):
                            print(f'FACTORED via groebner pair({a},{b}), deg_y={sp.degree(g, y)}')
                            return
    print('no factor')


if __name__ == '__main__':
    main()