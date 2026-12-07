import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.bound import rsa_key_poly
from lattice_search import poly as P
from flint import fmpz_mat

N = 2**1024 - 917
e = 2**1023 + 12345
v = rsa_key_poly(N)
def polys(m,t):
    out=[]
    for k in range(m+1):
        fk=P.pow(v,k)
        for i in range(m-k+1): out.append(('x',k,i,0,P.mul_mono(fk,i,0)))
        for j in range(1,t+1): out.append(('y',k,0,j,P.mul_mono(fk,0,j)))
    return out

logN=log2(N)
X = 1 << int(round(0.29*logN)); Y = 2*isqrt(N)+1
for (m,t) in ((2,1),(3,1),(3,2),(4,2)):
    rs = polys(m,t)
    monos = sorted({mo for *_,p in rs for mo in p})
    ids = {mo:i for i,mo in enumerate(monos)}
    M = [[0]*len(monos) for _ in rs]
    for r,(tag,k,i,j,p) in zip(M, rs):
        ep = m-k if tag=='x' else 0
        for (a,b),c in p.items():
            r[ids[(a,b)]] = c*(X**a)*(Y**b)*(e**ep)
    A = fmpz_mat(M)
    S = A.snf()
    diag = [abs(int(S[i,i])) for i in range(min(S.nrows(),S.ncols()))]
    nz = [d for d in diag if d]
    print('m',m,'t',t,'dim',len(M),'rank',A.rank(),'snf nonzero',len(nz))
    print('   smith bitlens', [d.bit_length() for d in nz])
    print('   sum bits', sum(d.bit_length() for d in nz))
