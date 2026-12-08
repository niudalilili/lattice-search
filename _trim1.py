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
f = rsa_key_poly(N)
def rows_full(m, t):
    out = []
    for k in range(m+1):
        fk = P.pow(f, k)
        for i in range(m-k+1): out.append(('x', k, i, Shift(P.mul_mono(fk, i, 0), m-k, 'x')))
        for j in range(1, t+1): out.append(('y', k, j, Shift(P.mul_mono(fk, 0, j), m-k, 'y')))
    return out
for m, t in ((4,1),(5,1),(6,1)):
    R = rows_full(m, t)
    rows, monos = build_matrix(inst, [r[3] for r in R])
    piv = [max(r[3].poly) for r in R]
    assert len(set(piv)) == len(piv), 'pivots not distinct'
    extra = [mo for mo in monos if mo not in set(piv)]
    print(f'm={m} t={t} rows={len(R)} monos={len(monos)} extra={extra[:10]}')
