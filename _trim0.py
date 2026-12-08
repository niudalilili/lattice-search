import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix
from lattice_search.bound import rsa_key_poly
from lattice_search import poly as P
from lattice_search.model import Shift
from lattice_search.lattice import log2_abs_det

N = (1<<1023) + 1199*(1<<512) + 0x123456789ABCDEF; E = (1<<1024)-159
X = 1 << int(round(0.26*log2(N))); Y = 4*isqrt(N)+1
inst = Instance(N=N, e=E, delta=0.26, X=X, Y=Y)
def shifts(m, t):
    f = rsa_key_poly(N); out = []
    for k in range(m+1):
        fk = P.pow(f, k)
        for i in range(m-k+1): out.append(Shift(P.mul_mono(fk, i, 0), m-k, 'x'))
        for j in range(1, t+1): out.append(Shift(P.mul_mono(fk, 0, j), m-k, 'y'))
    return out
for m, t in ((3,1),(4,1),(5,1)):
    rows, monos = build_matrix(inst, shifts(m, t))
    print(f'm={m} t={t}: rows={len(rows)} monomials={len(monos)} square={len(rows)==len(monos)} det={log2_abs_det(rows):.1f}')
    if len(rows) != len(monos):
        print('   extra monomials:', sorted(set(monos) - {max(s.poly) for s in shifts(m,t)})[:8])
