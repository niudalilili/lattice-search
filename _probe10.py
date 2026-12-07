import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, score, Shift, build_matrix
from lattice_search.bound import rsa_key_poly
from lattice_search import poly as P
from flint import fmpz_mat

N = 2**1024 - 917
e = 2**1023 + 12345
def inst(delta):
    X = 1 << int(round(delta*log2(N))); Y = 2*isqrt(N)+1
    return Instance(N=N,e=e,delta=delta,X=X,Y=Y)
F = {(1,0):N+1, (1,1):-1, (0,0):1, (0,1):1}

def sq(m,t):
    sh = []
    for k in range(m+1):
        Fk = P.pow(F,k)
        for i in range(m-k+1):
            for j in range(t+1):
                sh.append(Shift(P.mul_mono(Fk,i,j), m-k,'v'))
    return sh

for m in (1,2,3,4,5,6):
  for t in (1,2,3,4):
    sh = sq(m,t)
    rows,monos = build_matrix(inst(0.29), sh)
    n=len(rows); c=len(monos)
    if n!=c:
        print(f'm={m} t={t} dim={n}/{c} RECT'); continue
    A = fmpz_mat(rows)
    d = A.det()
    if d == 0:
        print(f'm={m} t={t} dim={n} SINGULAR'); continue
    s = score(inst(0.29), sh, m=m)
    print(f'm={m} t={t} dim={n} margin={s.margin:+.2f}')
