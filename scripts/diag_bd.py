"""Diagnose the gap between HH margin and actual vanishing for the BD family."""
import os
import sys
from math import log2

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import backends, family_bd, model
from lattice_search.instance import gen_rsa
from lattice_search.lattice import log2_abs_det, log2_int


def main():
    inst, sec = gen_rsa(512, 0.29, seed=11)
    shifts = family_bd.gen_bd(inst.N, inst.e, 6, 3)
    rows, monos = model.build_matrix(inst, shifts)
    dim = len(rows)
    print(f'dim={dim} rows, {len(monos)} monomials, square={dim == len(monos)}')
    l2d = log2_abs_det(rows)
    cond = model.score(inst, shifts)
    print(f'log2|det|={l2d:.2f}  margin={cond.margin:+.2f} bits  m=6  log2e={inst.log2_e:.2f}')
    print(f'log2 X={log2(inst.X):.2f}  log2 Y={log2(inst.Y):.2f}  log2(k)={log2(sec.k):.2f}  log2(y0)={log2(sec.y0):.2f}')

    # every row must be divisible by e^m at the root
    e_pow_m = inst.e ** 6
    bad = 0
    for idx, sh in enumerate(shifts[:5]):
        val = sum(c * (sec.k ** i) * (sec.y0 ** j) for (i, j), c in sh.poly.items()) * (inst.e ** sh.e_power)
        if val % e_pow_m:
            bad += 1
        print(f'  row{idx}: e_power={sh.e_power}  val/e^6 exact={val % e_pow_m == 0}')

    red = backends.reduce_basis(rows)
    best = min(red, key=lambda r: sum(x * x for x in r))
    nb2 = sum(x * x for x in best)
    l2n = 0.5 * log2_int(nb2) if nb2 else float('-inf')
    bound_log = (dim - 1) / 4 + l2d / dim
    print(f'||b1|| = 2^{l2n:.2f}   LLL bound 2^{bound_log:.2f}   e^6 = 2^{6 * inst.log2_e:.2f}')
    print(f'  |h| <= ||b1||*sqrt(dim) ~= 2^{l2n + 0.5 * log2(dim):.2f}  (must be < e^6)')

    # reconstruct h and evaluate at the true root
    h = {}
    for col, (i, j) in enumerate(monos):
        c = best[col]
        if c % (inst.X ** i * inst.Y ** j):
            print(f'  NON-DIVISIBLE at ({i},{j})')
        h[(i, j)] = c // (inst.X ** i * inst.Y ** j)
    hv = sum(c * (sec.k ** i) * (sec.y0 ** j) for (i, j), c in h.items())
    l2h = log2_int(hv) if hv else float('-inf')
    print(f'|h(k, y0)| = 2^{l2h:.2f}   vs e^6 = 2^{6 * inst.log2_e:.2f}  -> vanish={hv == 0}')
    if hv:
        print(f'  ratio log2(hv/e^6) = {l2h - 6 * inst.log2_e:+.2f} bits')


if __name__ == '__main__':
    main()