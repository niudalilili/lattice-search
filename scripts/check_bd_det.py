"""Validate the closed-form BD determinant against the exact FLINT determinant (G1)."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import bd_det, poly as P
from lattice_search.instance import gen_rsa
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


def main():
    inst, _ = gen_rsa(256, 0.25, seed=4)
    print(' m  t  dim   analytic      numeric      rel.err')
    worst = 0.0
    for m, t in [(2, 1), (3, 1), (3, 2), (4, 2), (5, 2)]:
        shifts = bd_shifts(inst.N, m, t)
        rows, monos = build_matrix(inst, shifts)
        assert len(rows) == len(monos), (m, t, len(rows), len(monos))
        ana = bd_det.log2_det(inst.log2_N, inst.log2_e, 0.25, m, t)
        num = log2_abs_det(rows)
        rel = abs(ana - num) / abs(num)
        worst = max(worst, rel)
        print(f'{m:2d} {t:2d} {len(rows):4d}  {ana:12.2f}  {num:12.2f}  {rel:.2e}')
    print(f'worst relative error: {worst:.2e}')


if __name__ == '__main__':
    main()