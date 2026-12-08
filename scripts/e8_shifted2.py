"""E8 correct design, v2: recover z0 from the resultant chain (root is z, not p+q)."""
import os
import sys
from math import log2

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import backends, poly as P, verify
from lattice_search.instance import check_factor, gen_rsa
from lattice_search.lattice import log2_abs_det
from lattice_search.model import Shift, build_matrix


def shifts_A(A, m, t):
    f = {(1, 0): A, (1, 1): -1, (0, 0): 1}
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


def run(bits, delta, known_bits, m=4, t=1, seed=5, verbose=False):
    inst, sec = gen_rsa(bits, delta, seed=seed)
    y0 = sec.y0
    sh = max(0, y0.bit_length() - known_bits)
    y_known = (y0 >> sh) << sh
    Z = 1 << sh if sh else inst.Y
    A = inst.N + 1 - y_known
    X = 1 << int(bits * delta)

    class Fake:
        pass

    fake = Fake()
    fake.N, fake.e, fake.X, fake.Y = inst.N, inst.e, X, Z
    fake.log2_N, fake.log2_e = log2(inst.N), log2(inst.e)

    shifts = shifts_A(A, m, t)
    rows, monos = build_matrix(fake, shifts)
    if len(rows) != len(monos):
        return f'known={known_bits}: NOT SQUARE {len(rows)}x{len(monos)}', False
    dim = len(rows)
    l2d = log2_abs_det(rows)
    margin = (m * fake.log2_e - 0.5 * log2(dim)) - (l2d / dim + (dim - 1) / 4)
    red = backends.reduce_basis(rows)
    polys = []
    for v in red:
        try:
            polys.append(verify.poly_from_vector([int(x) for x in v], monos, X, Z))
        except Exception:
            pass
    ok = False
    for a in range(len(polys)):
        for b in range(a + 1, len(polys)):
            try:
                coeffs = verify.resultant_wrt_x(polys[a], polys[b])
            except Exception:
                continue
            if not coeffs:
                continue
            for z in verify.integer_roots(coeffs):
                cand = y_known + int(z)
                disc = cand * cand - 4 * inst.N
                if disc < 0:
                    continue
                from math import isqrt
                r = isqrt(disc)
                if r * r != disc:
                    continue
                pp, qq = (cand + r) // 2, (cand - r) // 2
                if check_factor(inst.N, pp, qq):
                    ok = True
                    break
            if ok:
                break
        if ok:
            break
    return (f'known={known_bits} z_bits={sh} d={delta}: dim={dim} margin={margin:+.1f} recovered={ok}'), ok


if __name__ == '__main__':
    for kb in (0, 64, 128, 192):
        for d in (0.26, 0.30, 0.34, 0.38):
            msg, _ = run(512, d, kb)
            print(msg, flush=True)