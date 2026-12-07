"""Recovery v2: strip the common factor, then take resultants."""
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


def to_sympy(h):
    x, y = sp.symbols('x y')
    e = 0
    for (i, j), c in h.items():
        e += c * x ** i * y ** j
    return sp.Poly(e, x, y)


def main():
    inst, sec = gen_rsa(256, 0.14, seed=5)
    shifts = bd_shifts(inst.N, 3, 0)
    rows, monos = build_matrix(inst, shifts)
    red = backends.reduce_basis(rows)
    polys = []
    for v in red:
        try:
            polys.append(to_sympy(verify.poly_from_vector([int(t) for t in v], monos, inst.X, inst.Y)))
        except Exception:
            continue
    print(f'polys={len(polys)}')
    x, y = sp.symbols('x y')
    # strip the common factor shared by all
    q = polys[0]
    for p in polys[1:]:
        q = sp.gcd(q, p)
        if q.total_degree() == 0:
            break
    print('common gcd degree:', q.total_degree())
    if q.total_degree() > 0:
        polys = [sp.quo(p, q) if q.total_degree() else p for p in polys]
    best = None
    for a in range(len(polys)):
        for b in range(a + 1, len(polys)):
            r = sp.resultant(polys[a], polys[b], x)
            if r == 0:
                continue
            rp = sp.Poly(r, y)
            d = rp.degree()
            if d > 40:
                continue
            if best is None or d < best[0]:
                best = (d, rp)
    if not best:
        print('no non-degenerate resultant')
        return
    d, rp = best
    print(f'best resultant: deg_y={d}')
    roots = sp.roots(rp, y)
    print('integer roots found:', len(roots))
    for r in roots:
        if not isinstance(r, sp.Integer):
            continue
        s = int(r)          # p + q
        disc = s * s - 4 * inst.N
        if disc < 0:
            continue
        sq = sp.integer_nthroot(disc, 2)
        if sq[1]:
            pp = (s + sq[0]) // 2
            qq = (s - sq[0]) // 2
            if check_factor(inst.N, pp, qq):
                print('FACTORED', pp.bit_length(), qq.bit_length())
                return
    print('no factor from roots')


if __name__ == '__main__':
    main()