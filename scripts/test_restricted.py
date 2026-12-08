"""Test the literature y-shift restriction: k >= floor(m/t)*j (not 0..m)."""
import os
import sys
from math import log2

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import backends, poly as P, verify
from lattice_search.instance import gen_rsa
from lattice_search.lattice import log2_abs_det
from lattice_search.model import Shift, build_matrix


def shifts_restricted(N, m, t):
    f = {(1, 0): N + 1, (1, 1): -1, (0, 0): 1}
    fk = {(0, 0): 1}
    out = []
    k0 = lambda j: (m // t) * j if t else m + 1
    for k in range(m + 1):
        if k:
            fk = P.mul(fk, f)
        for i in range(m - k + 1):
            out.append(Shift(P.mul_mono(fk, i, 0), e_power=m - k, tag='x'))
        for j in range(1, t + 1):
            if k >= k0(j):
                out.append(Shift(P.mul_mono(fk, 0, j), e_power=m - k, tag='y'))
    return out


def run(bits, delta, m, t, seed=5):
    inst, sec = gen_rsa(bits, delta, seed=seed)
    shifts = shifts_restricted(inst.N, m, t)
    rows, monos = build_matrix(inst, shifts)
    if len(rows) != len(monos):
        return f'd={delta} m={m} t={t}: NOT SQUARE ({len(rows)}x{len(monos)})'
    dim = len(rows)
    l2d = log2_abs_det(rows)
    margin = (m * inst.log2_e - 0.5 * log2(dim)) - (l2d / dim + (dim - 1) / 4)
    red = backends.reduce_basis(rows)
    res = verify.recover_factors(inst, red, monos)
    ok = bool(res) and res[0] * res[1] == inst.N
    return f'd={delta} m={m} t={t}: dim={dim} margin={margin:+.1f} recovered={ok}'


if __name__ == '__main__':
    bits = 512
    for (m, t) in [(4, 2), (6, 2), (6, 3)]:
        for d in (0.24, 0.26, 0.27, 0.28):
            print(run(bits, d, m, t), flush=True)