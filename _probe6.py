import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix, Shift
from lattice_search.bound import rsa_key_poly
from lattice_search import poly as P

N = 2**1024 - 917
e = 2**1023 + 12345
X = 1 << 297
Y = 2*isqrt(N)+1
inst = Instance(N=N,e=e,delta=0.29,X=X,Y=Y)
f = rsa_key_poly(N)
m,t=2,1
Sh=[]
for k in range(m+1):
    fk=P.pow(f,k)
    for i in range(m-k+1):
        Sh.append(Shift(P.mul_mono(fk,i,0), m-k,'x'))
    for j in range(1,t+1):
        Sh.append(Shift(P.mul_mono(fk,0,j), 0,'y'))
rows,monos=build_matrix(inst,Sh)
idx={mo:i for i,mo in enumerate(monos)}
for s,r in zip(Sh,rows):
    supp=[(monos[i], '%.0f'%log2(abs(x)) if x else '0') for i,x in enumerate(r) if x]
    print(s.tag, 'e^%d'%s.e_power, 'lead', max(s.poly), '->', supp)
