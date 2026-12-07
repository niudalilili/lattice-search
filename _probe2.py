import sys, time
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.bound import rsa_key_poly
from lattice_search import poly as P
from lattice_search.model import Instance, score

def rows_of(N, m, t, with_e=False):
    f = rsa_key_poly(N)
    Sh = []
    from lattice_search.model import Shift
    for k in range(m+1):
        fk = P.pow(f, k)
        for i in range(m-k+1):
            Sh.append(Shift(P.mul_mono(fk, i, 0), m-k, 'x'))
        for j in range(1, t+1):
            Sh.append(Shift(P.mul_mono(fk, 0, j), (m-k if with_e else 0), 'y'))
    return Sh

N = 2**1024 - 917
e = 2**1023 + 12345
def mk(delta):
    X = 1 << int(round(delta*log2(N)))
    Y = 2*isqrt(N)+1
    return Instance(N=N, e=e, delta=delta, X=X, Y=Y)

for m in (2,3,4,5,6,7,8):
    for t in (1, 2, max(1,m//2), m):
        inst = mk(0.29)
        s1 = score(inst, rows_of(N,m,t,False), m=m)
        s2 = score(inst, rows_of(N,m,t,True), m=m)
        print(f'm={m} t={t} correct dim={s1.dim} margin={s1.margin:+.2f} | briefed dim={s2.dim} margin={s2.margin:+.2f}')
