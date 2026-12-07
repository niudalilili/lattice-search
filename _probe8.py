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
v = rsa_key_poly(N)
T={(0,0):1, (0,1):1}
F = {(1,0):N+1, (1,1):-1, (0,0):1, (0,1):1}   # v*(1+u) = v + u*v

def lin_shifts(N,m,t):
    out=[]
    for k in range(m+1):
        Fk=P.pow(F,k)
        for i in range(m-k+1):
            out.append(Shift(P.mul_mono(Fk,i,0), m-k,'v'))
        for j in range(1,t+1):
            out.append(Shift(P.mul_mono(Fk,0,j), 0,'y'))
    return out

for m in (2,3,4,5,6):
  for t in (1,2,3):
    Sh = lin_shifts(N,m,t)
    rows,monos = build_matrix(inst(), Sh)
    print('m',m,'t',t,'dim',len(rows),'cols',len(monos),'det',log2_abs_det(rows) if len(rows)==len(monos) else 'RECT')
