"""At a positive-margin point, do the short vectors actually vanish at the root?"""
import os
import sys
from math import log2

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import backends, poly as P
from lattice_search.instance import gen_rsa
from lattice_search.lattice import log2_abs_det, log2_int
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
    m, t = 3, 0
    shifts = bd_shifts(inst.N, m, t)
    rows, monos = build_matrix(inst, shifts)
    dim = len(rows)
    l2d = log2_abs_det(rows)
    margin = (m * inst.log2_e - 0.5 * log2(dim)) - (l2d / dim + (dim - 1) / 4)
    print(f'dim={dim} margin={margin:+.1f}  e^{m} = 2^{m * inst.log2_e:.1f}')
    red = backends.reduce_basis(rows)
    for idx, vec in enumerate(red[:5]):
        vec = [int(x) for x in vec]
        h = {}
        okdiv = True
        for col, (i, j) in enumerate(monos):
            q, r = divmod(vec[col], inst.X ** i * inst.Y ** j)
            if r:
                okdiv = False
            h[(i, j)] = q
        hv = sum(c * (sec.k ** i) * (sec.y0 ** j) for (i, j), c in h.items())
        n2 = sum(x * x for x in vec)
        print(f'  vec{idx}: ||v||=2^{0.5 * log2_int(n2):.1f} divisible={okdiv} h(root)=2^{log2_int(hv):.1f} vanish={hv == 0}')


if __name__ == '__main__':
    main()