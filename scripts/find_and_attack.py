"""Find an (m,t,delta) with exact margin > 30 bits and run the full attack (G3)."""
import os
import sys
from math import log2

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import backends, poly as P, verify
from lattice_search.instance import check_factor, gen_rsa
from lattice_search.lattice import log2_abs_det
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


def exact_margin(inst, m, t):
    shifts = bd_shifts(inst.N, m, t)
    rows, monos = build_matrix(inst, shifts)
    if len(rows) != len(monos):
        return None, None, None
    dim = len(rows)
    l2d = log2_abs_det(rows)
    return (m * inst.log2_e - 0.5 * log2(dim)) - (l2d / dim + (dim - 1) / 4), dim, shifts


def main():
    bits = 256
    for delta in (0.14, 0.16, 0.18, 0.20):
        inst, sec = gen_rsa(bits, delta, seed=5)
        for m in (3, 4, 5, 6, 7, 8):
            for t in (0, 1, 2, 3):
                mar, dim, shifts = exact_margin(inst, m, t)
                if mar is not None and mar > 30:
                    print(f'HIT delta={delta} m={m} t={t} dim={dim} margin={mar:+.1f}')
                    rows, monos = build_matrix(inst, shifts)
                    red = backends.reduce_basis(rows)
                    polys = []
                    for vec in red[:8]:
                        try:
                            polys.append(verify.poly_from_vector([int(x) for x in vec], monos, inst.X, inst.Y))
                        except Exception:
                            pass
                    res = verify.recover_from_polys(polys, inst)
                    print('   recovered:', bool(res), res and check_factor(inst.N, *res))
                    return
    print('no parameter triple with margin > 30 found in the grid')


if __name__ == '__main__':
    main()