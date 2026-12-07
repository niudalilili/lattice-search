"""End-to-end check: canonical BD family -> LLL -> resultant -> factors (G3)."""
import os
import sys
from math import log2

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import backends, bd_det, poly as P, verify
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


def main(bits=256, delta=0.24, m=8, t=4, seed=5):
    inst, sec = gen_rsa(bits, delta, seed=seed)
    shifts = bd_shifts(inst.N, m, t)
    rows, monos = build_matrix(inst, shifts)
    dim = len(rows)
    l2d = log2_abs_det(rows)
    margin = (m * inst.log2_e - 0.5 * log2(dim)) - (l2d / dim + (dim - 1) / 4)
    print(f'bits={bits} delta={delta} m={m} t={t} dim={dim} margin={margin:+.2f}')
    em = inst.e ** m
    bad = sum(1 for sh in shifts
              if sum(c * (sec.k ** i) * (sec.y0 ** j) for (i, j), c in sh.poly.items()) * inst.e ** sh.e_power % em)
    print(f'rows not divisible by e^m at root: {bad}/{len(shifts)}')
    red = backends.reduce_basis(rows)
    polys = []
    for vec in red[:10]:
        vec = [int(x) for x in vec]
        try:
            polys.append(verify.poly_from_vector(vec, monos, inst.X, inst.Y))
        except Exception as exc:
            print('  skip vector:', exc)
    print(f'reconstructed {len(polys)} polynomials')
    res = verify.recover_from_polys(polys, inst)
    if res:
        p, q = res
        print(f'FACTORED: {p.bit_length()}b x {q.bit_length()}b, valid={check_factor(inst.N, p, q)}')
    else:
        print('no factor recovered')


if __name__ == '__main__':
    main()