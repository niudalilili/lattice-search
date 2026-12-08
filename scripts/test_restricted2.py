"""Restricted y-shifts, with the column set = the pivot monomials (as the literature does)."""
import os
import sys
from math import log2

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import backends, poly as P, verify
from lattice_search.instance import gen_rsa
from lattice_search.lattice import log2_abs_det
from lattice_search.model import Shift


def shifts_restricted(N, m, t):
    f = {(1, 0): N + 1, (1, 1): -1, (0, 0): 1}
    fk = {(0, 0): 1}
    rows = []
    for k in range(m + 1):
        if k:
            fk = P.mul(fk, f)
        for i in range(m - k + 1):
            rows.append((Shift(P.mul_mono(fk, i, 0), e_power=m - k, tag='x'), (i + k, k)))
        for j in range(1, t + 1):
            if k >= (m // t) * j:
                rows.append((Shift(P.mul_mono(fk, 0, j), e_power=m - k, tag='y'), (k, j + k)))
    return rows


def build(inst, rows):
    piv = sorted({p for _, p in rows})
    idx = {p: c for c, p in enumerate(piv)}
    M = []
    for sh, _p in rows:
        row = [0] * len(piv)
        ok = True
        for (i, j), c in sh.poly.items():
            if (i, j) not in idx:
                ok = False
                continue
            row[idx[(i, j)]] = c * (inst.X ** i) * (inst.Y ** j) * (inst.e ** sh.e_power)
        M.append(row)
        if not ok:
            return None, None, False
    return M, piv, len(M) == len(piv)


def run(bits, delta, m, t, seed=5):
    inst, sec = gen_rsa(bits, delta, seed=seed)
    rows = shifts_restricted(inst.N, m, t)
    M, piv, square = build(inst, rows)
    if M is None:
        return f'd={delta} m={m} t={t}: support outside pivot set'
    if not square:
        return f'd={delta} m={m} t={t}: not square {len(M)}x{len(piv)}'
    dim = len(M)
    l2d = log2_abs_det(M)
    margin = (m * inst.log2_e - 0.5 * log2(dim)) - (l2d / dim + (dim - 1) / 4)
    red = backends.reduce_basis(M)
    res = verify.recover_factors(inst, red, piv)
    ok = bool(res) and res[0] * res[1] == inst.N
    return f'd={delta} m={m} t={t}: dim={dim} margin={margin:+.1f} recovered={ok}'


if __name__ == '__main__':
    for (m, t) in [(4, 2), (6, 2), (6, 3), (10, 4)]:
        for d in (0.24, 0.26, 0.27, 0.28):
            print(run(512, d, m, t), flush=True)