import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix, Shift
from lattice_search.lattice import log2_abs_det
from lattice_search.bound import rsa_key_poly
from lattice_search import poly as P

N = 2**1024 - 917
e = 2**1023 + 12345
X = 1 << 297
Y = 2*isqrt(N)+1
def inst(): return Instance(N=N,e=e,delta=0.29,X=X,Y=Y)
F = {(1,0):N+1, (1,1):-1, (0,0):1, (0,1):1}

for m in (1,2,3,4):
  for t in (1,2,3):
    sh = []
    for k in range(m+1):
        Fk = P.pow(F,k)
        for i in range(m-k+1):
            for j in range(t+1):
                sh.append(Shift(P.mul_mono(Fk,i,j), m-k,'v'))
        for j in range(t+1):
            sh.append(Shift(P.mul_mono(Fk,0,j), 0,'y'))
    rows,monos = build_matrix(inst(), sh)
    print(f'm={m} t={t} rows={len(rows)} cols={len(monos)}')
