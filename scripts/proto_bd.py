"""Prototype: canonical BD shift family (both blocks carry e^(m-k)) and its vanishing test."""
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


def run(bits, delta, m, t, seed):
    inst, sec = gen_rsa(bits, delta, seed=seed)
    shifts = bd_shifts(inst.N, m, t)
    rows, monos = build_matrix(inst, shifts)
    em = inst.e ** m
    div = all(any(True for _ in [0]) for _ in [0])
    bad = 0
    for sh in shifts:
        val = sum(c * (sec.k ** i) * (sec.y0 ** j) for (i, j), c in sh.poly.items()) * inst.e ** sh.e_power
        if val % em:
            bad += 1
    sq = len(rows) == len(monos)
    print(f'[{bits}b d={delta} m={m} t={t}] rows={len(rows)} cols={len(monos)} square={sq} bad_rows={bad}')
    if not sq:
        return
    l2d = log2_abs_det(rows)
    dim = len(rows)
    margin = (m * inst.log2_e - 0.5 * log2(dim)) - (l2d / dim + (dim - 1) / 4)
    red = backends.reduce_basis(rows)
    ok = 0
    for vec in red[:4]:
        h = {}
        good = True
        for col, (i, j) in enumerate(monos):
            q, r = divmod(vec[col], inst.X ** i * inst.Y ** j)
            if r:
                good = False
                break
            h[(i, j)] = q
        if not good:
            continue
        hv = sum(c * (sec.k ** i) * (sec.y0 ** j) for (i, j), c in h.items())
        if hv == 0:
            ok += 1
    print(f'  dim={dim} log2det={l2d:.1f} margin={margin:+.1f} vanish_in_top4={ok}')


if __name__ == '__main__':
    for (m, t) in [(2, 1), (3, 1), (4, 2), (6, 3)]:
        run(512, 0.29, m, t, 11)