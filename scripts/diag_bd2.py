"""Check the lattice-membership invariant: every row must vanish mod e^m at the root."""
import os
import sys
from math import log2

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import backends, family_bd, model
from lattice_search.instance import gen_rsa
from lattice_search.lattice import log2_int


def main():
    inst, sec = gen_rsa(512, 0.29, seed=11)
    k, y0 = sec.k, sec.y0
    shifts = family_bd.gen_bd(inst.N, inst.e, 6, 3)
    em = inst.e ** 6
    bad = []
    for idx, sh in enumerate(shifts):
        val = sum(c * (k ** i) * (y0 ** j) for (i, j), c in sh.poly.items())
        val *= inst.e ** sh.e_power
        if val % em:
            bad.append((idx, sh.e_power, sh.tag, val % em == 0))
    print(f'rows={len(shifts)} not-divisible-by-e^6: {len(bad)}')
    for b in bad[:6]:
        print('   ', b)
    # tag histogram
    from collections import Counter
    print('tags:', Counter(s.tag for s in shifts))
    print('e_powers:', Counter(s.e_power for s in shifts))

    rows, monos = model.build_matrix(inst, shifts)
    red = backends.reduce_basis(rows)
    best = min(red, key=lambda r: sum(x * x for x in r))
    h = {}
    for col, (i, j) in enumerate(monos):
        c = best[col]
        q, rem = divmod(c, inst.X ** i * inst.Y ** j)
        assert rem == 0, (col, i, j)
        h[(i, j)] = q
    hv = sum(c * (k ** i) * (y0 ** j) for (i, j), c in h.items())
    print(f'h(k,y0) = 2^{log2_int(hv):.2f}, h mod e^6 = {hv % em == 0}')
    # is the reduced row an integer combination of the rows?  check mod e^6 per column
    print('hv mod e =', hv % inst.e)


if __name__ == '__main__':
    main()