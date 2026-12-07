from fractions import Fraction
import sympy
from lattice_search.model import build_matrix, Shift
from lattice_search.instance import gen_rsa
from lattice_search import det_analysis as D
import math

N, sec = gen_rsa(bits=128, delta=0.28, seed=7)
f = {(1, 0): N.N + 1, (1, 1): -1, (0, 0): 1}

def pmul(a, b):
    o = {}
    for (i, j), ca in a.items():
        for (k, l), cb in b.items():
            o[(i + k, j + l)] = o.get((i + k, j + l), 0) + ca * cb
    return {k: v for k, v in o.items() if v}

def ppow(p, n):
    o = {(0, 0): 1}
    for _ in range(n):
        o = pmul(o, p)
    return o

for m, t in [(2, 1), (3, 1)]:
    shifts = []
    for k in range(m + 1):
        fk = ppow(f, k)
        for i in range(m - k + 1):
            shifts.append(Shift({(a + i, b): c for (a, b), c in fk.items()}, m - k, 'x'))
    for k in range(m + 1):
        fk = ppow(f, k)
        for j in range(1, t + 1):
            shifts.append(Shift({(a, b + j): c for (a, b), c in fk.items()}, m - k, 'y'))
    rows, monos = build_matrix(N, shifts)
    M = sympy.Matrix(rows)
    print('m', m, 'dim', len(rows), 'rank', M.rank(), 'det0', M.det() == 0)
    d = M.det()
    if d != 0:
        print('  exact log2', float(sympy.log(abs(d), 2)))
    print('  tri diag', D.triangular_structure(shifts, {0: 1, 1: -1}))
    print('  analytic', D.log2_det_analytic(N, shifts))
