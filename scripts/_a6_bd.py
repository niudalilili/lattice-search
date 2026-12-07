import time
from lattice_search.model import Shift
from lattice_search import det_analysis as D
from lattice_search import lattice as L
from lattice_search.instance import gen_rsa
from lattice_search.model import build_matrix

N, sec = gen_rsa(bits=256, delta=0.28, seed=7)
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
m, t = 3, 1
shifts = []
for k in range(m + 1):
    fk = ppow(f, k)
    for i in range(m - k + 1):
        shifts.append(Shift({(a + i, b): c for (a, b), c in fk.items()}, m - k, 'x'))
for k in range(m + 1):
    fk = ppow(f, k)
    for j in range(1, t + 1):
        shifts.append(Shift({(a, b + j): c for (a, b), c in fk.items()}, m - k, 'y'))
print('dim', len(shifts))
t0 = time.perf_counter()
tri = D.triangular_structure(shifts)
t1 = time.perf_counter()
print('tri', tri)
print('tri time %.1f ms' % ((t1 - t0) * 1e3))
t2 = time.perf_counter()
det = D.det_analytic(N, shifts)
t3 = time.perf_counter()
print('det bits', abs(det).bit_length() if det else None, 'time %.1f ms' % ((t3 - t2) * 1e3))
t4 = time.perf_counter()
ana = D.log2_det_analytic(N, shifts)
t5 = time.perf_counter()
print('analytic', ana, 'time %.1f ms' % ((t5 - t4) * 1e3))
t6 = time.perf_counter()
num = L.log2_abs_det(build_matrix(N, shifts)[0])
t7 = time.perf_counter()
print('numeric', num, 'time %.1f ms' % ((t7 - t6) * 1e3))
print('diff', ana - num)

N2, _ = gen_rsa(bits=64, delta=0.28, seed=7)
print('64-bit, same shifts: det bits', abs(D.det_analytic(N2, shifts)).bit_length())
print('exact check', D.flint_exact_log2_det(build_matrix(N2, shifts)[0]) - D.log2_det_analytic(N2, shifts))

# symmetry
sw = [Shift({(j, i): c for (i, j), c in s.poly.items()}, s.e_power) for s in shifts]
print('swapped default', D.triangular_structure(sw))
print('sym structure', D.symmetric_structure(sw) is not None)
S, _ = gen_rsa(bits=64, delta=0.28, seed=11)
print('sym det bits', abs(D.det_analytic(S, sw)).bit_length())
print('sym exact log2 diff', D.flint_exact_log2_det(build_matrix(S, sw)[0]) - D.log2_det_analytic(S, sw))
