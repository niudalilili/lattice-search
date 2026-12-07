import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import itertools
from math import log2, isqrt
from lattice_search.bound import rsa_key_poly
from lattice_search import poly as P
from lattice_search.model import Instance, build_matrix, Shift

N = 2**1024 - 917
v = rsa_key_poly(N)
def polys(m,t):
    out=[]
    for k in range(m+1):
        fk=P.pow(v,k)
        for i in range(m-k+1): out.append(('x',k,i,0,P.mul_mono(fk,i,0)))
        for j in range(1,t+1): out.append(('y',k,0,j,P.mul_mono(fk,0,j)))
    return out

def support(rows_):
    return [tuple(sorted(set(p))) for *_,p in rows_]

m,t = 3,2
rows_ = polys(m,t)
monos = sorted({mo for *_,p in rows_ for mo in p})
print('monos', len(monos))
# brute force all systems of distinct representatives
cnt=0
for perm in itertools.product(range(len(monos)), repeat=len(rows_)):
    if len(set(perm)) < len(rows_): continue
    ok = all(monos[perm[i]] in rows_[i][4] for i in range(len(rows_)))
    if ok: cnt+=1
print('SDR count', cnt)
