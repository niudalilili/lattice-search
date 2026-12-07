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
inst = Instance(N=N,e=e,delta=0.29,X=X,Y=Y)
f = rsa_key_poly(N)
for (m,t) in ((2,1),(3,1),(4,1)):
    Sh=[]
    for k in range(m+1):
        fk = P.pow(f,k)
        for i in range(m-k+1):
            Sh.append(Shift(P.mul_mono(fk,i,0), m-k, 'x'))
        for j in range(1,t+1):
            Sh.append(Shift(P.mul_mono(fk,0,j), 0, 'y'))
    rows, monos = build_matrix(inst, Sh)
    # find first row with all-zero? check zero columns
    ncol=len(monos)
    colzero=[c for c in range(ncol) if all(r[c]==0 for r in rows)]
    rowzero=[i for i,r in enumerate(rows) if all(x==0 for x in r)]
    print('m',m,'t',t,'rows',len(rows),'cols',ncol,'zerocols',len(colzero),'zerorows',len(rowzero), 'det', log2_abs_det(rows))
    print('  mono sample', monos[:5], monos[-5:])
    if colzero: print('  zerocol monos', [monos[c] for c in colzero])
