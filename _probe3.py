import sys, traceback
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, score, build_matrix
from lattice_search.lattice import log2_abs_det
from lattice_search.bound import rsa_key_poly
from lattice_search import poly as P
from lattice_search.model import Shift

N = 2**1024 - 917
e = 2**1023 + 12345
X = 1 << 297
Y = 2*isqrt(N)+1
inst = Instance(N=N,e=e,delta=0.29,X=X,Y=Y)
Sh = []
f = rsa_key_poly(N)
for k in range(3):
    fk = P.pow(f,k)
    for i in range(3-k):
        Sh.append(Shift(P.mul_mono(fk,i,0), 2-k, 'x'))
rows, monos = build_matrix(inst, Sh)
for r in rows:
    print([ '%.2f'%log2(abs(x)) if x else '-inf' for x in r])
print('det', log2_abs_det(rows))
# count rows vs cols
print('rows', len(rows), 'cols', len(monos))
