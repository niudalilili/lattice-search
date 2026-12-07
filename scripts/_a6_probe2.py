import math, time, random
from fractions import Fraction
from lattice_search.model import build_matrix, Shift, Instance
from lattice_search import lattice as L
from lattice_search import det_analysis as D
from lattice_search.instance import gen_rsa

def bareiss_det_int(M):
    n = len(M)
    a = [row[:] for row in M]
    sign = 1
    prev = 1
    for k in range(n - 1):
        # pivot swap: no zero on the diagonal for these matrices, but be safe
        if a[k][k] == 0:
            for r in range(k + 1, n):
                if a[r][k]:
                    a[k], a[r] = a[r], a[k]; sign = -sign; break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) // prev
        prev = a[k][k]
        for i in range(k + 1, n):
            a[i][k] = 0
    return sign * a[n - 1][n - 1]

for bits in (128, 256):
    N, sec = gen_rsa(bits=bits, delta=0.28, seed=7)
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
        t0 = time.perf_counter()
        exact = bareiss_det_int(rows)
        t1 = time.perf_counter()
        t2 = time.perf_counter()
        try:
            num = L.log2_abs_det(rows)
        except ValueError as e:
            num = 'ValueError: ' + str(e)
        t3 = time.perf_counter()
        ana = D.log2_det_analytic(N, shifts)
        t4 = time.perf_counter()
        print(bits, 'bits m', m, 'dim', len(rows), 'exact_bits', abs(exact).bit_length(),
              'log2exact', round(math.log2(abs(exact)), 9), 'analytic', round(ana, 9),
              'numeric', (round(num, 9) if isinstance(num, float) else num),
              'bareiss_ms', round((t1 - t0) * 1e3, 1), 'numeric_ms', round((t3 - t2) * 1e3, 1), 'analytic_ms', round((t4 - t3) * 1e3, 1))
        print('   repr num', num, 'rel', (abs(ana - num) / max(abs(ana), 1)) if isinstance(num, float) else None)
        print('   reapply L on transposed:', end=' ')
        try:
            T = [list(r) for r in zip(*rows)]
            print(L.log2_abs_det(T))
        except ValueError as e:
            print('ValueError', e)
