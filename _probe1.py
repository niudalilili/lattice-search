import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.bound import rsa_key_poly
from lattice_search import poly as P

def rows_of(N, e, m, t, with_e=False):
    f = rsa_key_poly(N)
    out = []
    for k in range(m+1):
        fk = P.pow(f, k)
        for i in range(m-k+1):
            out.append((P.mul_mono(fk, i, 0), m-k, 'x'))
        for j in range(1, t+1):
            out.append((P.mul_mono(fk, 0, j), (m-k if with_e else 0), 'y'))
    return out

N = 2**1024 - 1
e = N
for m in (2,3,4,5):
    for t in (1,2,3):
        rs = rows_of(N, e, m, t)
        print('m',m,'t',t,'rows',len(rs),'monos', len({mo for p,_,_ in rs for mo in p}))
