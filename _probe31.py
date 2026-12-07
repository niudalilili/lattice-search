import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix
from lattice_search.lattice import log2_abs_det
from lattice_search.bound import rsa_key_poly
from lattice_search import poly as P
from lattice_search.model import Shift
from flint import fmpz_mat

N = (1 << 511) + 12345 * (1 << 255) + 7
e = (1 << 512) - 159
X = 1 << int(round(0.29*log2(N))); Y = 2*isqrt(N)+1
inst = Instance(N=N,e=e,delta=0.29,X=X,Y=Y)
f=rsa_key_poly(N)
for (m,t) in ((2,1),(3,1),(3,2)):
    sh=[]
    for k in range(m+1):
        fk=P.pow(f,k)
        for i in range(m-k+1):
            sh.append(Shift(P.mul_mono(fk,i,0), m-k,'x'))
        for j in range(1,t+1):
            sh.append(Shift(P.mul_mono(fk,0,j), 0,'y'))
    rows,monos=build_matrix(inst,sh)
    print('m',m,'t',t,'dim',len(rows),'cols',len(monos),'log2_abs_det',log2_abs_det(rows))
    print('   monos',monos)
    for r in rows[:5]: print('   ', ['%.1f'%log2(abs(x)) if x else '-' for x in r])
