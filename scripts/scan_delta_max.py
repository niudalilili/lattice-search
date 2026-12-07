"""E2: empirical delta_max(m) for the canonical BD family (t optimised per m)."""
import os
import sys
from math import log2

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import poly as P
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


def margin_at(bits, delta, m, t, seed=5):
    inst, sec = gen_rsa(bits, delta, seed=seed)
    shifts = bd_shifts(inst.N, m, t)
    rows, monos = build_matrix(inst, shifts)
    if len(rows) != len(monos):
        return None
    dim = len(rows)
    l2d = log2_abs_det(rows)
    return (m * inst.log2_e - 0.5 * log2(dim)) - (l2d / dim + (dim - 1) / 4)


def delta_max(bits, m, seed=5):
    def best_margin(delta):
        vals = [margin_at(bits, delta, m, t, seed) for t in range(0, m + 2)]
        vals = [v for v in vals if v is not None]
        return max(vals) if vals else None
    lo, hi = 0.20, 0.35
    if best_margin(hi) is not None and best_margin(hi) > 0:
        return hi
    for _ in range(22):
        mid = (lo + hi) / 2
        v = best_margin(mid)
        if v is not None and v > 0:
            lo = mid
        else:
            hi = mid
    return lo


if __name__ == '__main__':
    bits = int(sys.argv[1]) if len(sys.argv) > 1 else 256
    print(f'bits={bits}')
    print(' m  dim   delta_max(m)')
    for m in range(2, 9):
        d = delta_max(bits, m)
        dim = (m + 1) * (m + 2) // 2 + (m + 1) * min(m, m)
        print(f'{m:2d} {dim:4d}   {d:.4f}')