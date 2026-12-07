"""Why does recovery fail even though every short vector vanishes at the root?"""
import os
import sys
from math import log2

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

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


def main():
    inst, sec = gen_rsa(256, 0.14, seed=5)
    shifts = bd_shifts(inst.N, 3, 0)
    rows, monos = build_matrix(inst, shifts)
    red = backends.reduce_basis(rows)
    polys = [verify.poly_from_vector([int(x) for x in v], monos, inst.X, inst.Y) for v in red]
    print('degrees:', [(max(i for i, _ in h), max(j for _, j in h)) for h in polys[:4]])
    for a in range(3):
        for b in range(a + 1, 4):
            try:
                coeffs = verify.resultant_wrt_x(polys[a], polys[b])
            except Exception as exc:
                print(f'  pair({a},{b}) resultant raised: {exc}')
                continue
            if coeffs is None:
                print(f'  pair({a},{b}) resultant None')
                continue
            val = sum(c * (sec.y0 ** i) for i, c in enumerate(coeffs))
            print(f'  pair({a},{b}) deg_y={len(coeffs) - 1} vanish_at_y0={val == 0}')
    print('y0 =', sec.y0)


if __name__ == '__main__':
    main()