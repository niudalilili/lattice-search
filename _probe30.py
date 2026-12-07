import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix, Shift
from lattice_search.lattice import log2_abs_det
from lattice_search import poly as P
from lattice_search.bound import rsa_key_poly
from flint import fmpz_mat

N = (1<<1023) + 1199 * (1<<512) + 0x123456789ABCDEF
e = (1<<1024) - 159
def mk(delta):
    X = 1 << int(round(delta*log2(N))); Y = 2*isqrt(N)+1
    return Instance(N=N,e=e,delta=delta,X=X,Y=Y)
f=rsa_key_poly(N)
for m in (2,3,4,5,6,7):
    sh=[]
    for k in range(m+1):
        fk=P.pow(f,k)
        for i in range(m-k+1):
            for j in range(m-k+1-i):
                sh.append(Shift(P.mul_mono(fk,i,j), m-k,'f'))
    rows,monos=build_matrix(mk(0.29), sh)
    if len(rows)!=len(monos): print(m,'rect/rank-deficient'); continue
    d=fmpz_mat(rows).det()
    print(m,'dim',len(rows),'exact',log2(abs(int(d))) if d else 'SING','log2_abs_det',log2_abs_det(rows))
