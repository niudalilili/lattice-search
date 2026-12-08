"""E8 correct design: known high bits of y0 -> shift the variable, do not shrink Y."""
import os
import sys
from math import log2

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import backends, poly as P, verify
from lattice_search.instance import check_factor, gen_rsa
from lattice_search.lattice import log2_abs_det
from lattice_search.model import Shift, build_matrix


def shifts_A(A, m, t, e):
    """BD shifts for f(x,z) = x(A - z) + 1, both blocks carrying e^(m-k)."""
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


def run(bits, delta, known_bits, m=4, t=1, seed=5):
    inst, sec = gen_rsa(bits, delta, seed=seed)
    y0 = sec.y0
    # the adversary knows the top `known_bits` of y0 and nothing else
    shift = max(0, y0.bit_length() - known_bits)
    y_known = (y0 >> shift) << shift
    z0 = y0 - y_known
    Z = 1 << shift
    A = inst.N + 1 - y_known
    class Fake:
        pass
    fake = Fake()
    fake.N, fake.e = inst.N, inst.e
    fake.X = 1 << int(bits * delta)
    fake.Y = Z
    fake.log2_N = log2(inst.N)
    fake.log2_e = log2(inst.e)
    fake.log2_X = log2(fake.X)
    fake.log2_Y = log2(Z)
    shifts = shifts_A(A, m, t, inst.e)
    rows, monos = build_matrix(fake, shifts)
    if len(rows) != len(monos):
        return f'known={known_bits}: NOT SQUARE {len(rows)}x{len(monos)}'
    dim = len(rows)
    l2d = log2_abs_det(rows)
    margin = (m * fake.log2_e - 0.5 * log2(dim)) - (l2d / dim + (dim - 1) / 4)
    red = backends.reduce_basis(rows)
    found = None
    polys = []
    for v in red:
        try:
            polys.append(verify.poly_from_vector([int(x) for x in v], monos, fake.X, Z))
        except Exception:
            pass
    res = verify.recover_from_polys(polys, fake) if hasattr(verify, 'recover_from_polys') else None
    ok = False
    if res:
        try:
            p, q = res
            ok = check_factor(inst.N, p, q)
        except Exception:
            ok = False
    return (f'known={known_bits} (z_bits={shift}) d={delta}: dim={dim} margin={margin:+.1f} '
            f'recovered={ok}')


if __name__ == '__main__':
    for kb in (0, 64, 128, 192):
        for d in (0.26, 0.30, 0.34):
            print(run(512, d, kb), flush=True)