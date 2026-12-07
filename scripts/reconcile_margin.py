"""Reconcile: exact lattice margin vs bd_det closed form vs A5's hand inversion."""
import os
import sys
from math import log2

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
    inst, sec = gen_rsa(512, 0.29, seed=11)
    m, t = 6, 3
    shifts = bd_shifts(inst.N, m, t)
    rows, monos = build_matrix(inst, shifts)
    dim = len(rows)
    exact = log2_abs_det(rows)
    margin_exact = (m * inst.log2_e - 0.5 * log2(dim)) - (exact / dim + (dim - 1) / 4)
    closed = bd_det.log2_det(inst.log2_N, inst.log2_e, 0.29, m, t)
    margin_closed = bd_det.margin(inst.log2_N, inst.log2_e, 0.29, m, t)
    print(f'dim={dim}')
    print(f'exact   log2det={exact:.2f}  margin={margin_exact:+.2f}')
    print(f'closed  log2det={closed:.2f}  margin={margin_closed:+.2f}')
    e_sum = sum(s.e_power for s in shifts)
    print(f'sum(e_power)={e_sum}   m*dim={m * dim}   <-- A5 assumed m*dim')
    print(f'log2e={inst.log2_e:.2f}')


if __name__ == '__main__':
    main()