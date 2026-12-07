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
for variant in ('rect','bd'):
  for m in (1,2):
    inst = Instance(N=N,e=e,delta=0.29,X=X,Y=Y)
    f = rsa_key_poly(N)
    Sh=[]
    if variant=='rect':
      for k in range(m+1):
        fk=P.pow(f,k)
        for i in range(m-k+1):
          for j in range(m-k+1-i):
            Sh.append(Shift(P.mul_mono(fk,i,j), m-k,'f'))
    else:
      for k in range(m+1):
        fk=P.pow(f,k)
        for i in range(m-k+1):
          Sh.append(Shift(P.mul_mono(fk,i,0), m-k,'x'))
        for j in range(1,2):
          Sh.append(Shift(P.mul_mono(fk,0,j), 0,'y'))
    rows,monos=build_matrix(inst,Sh)
    print(variant,'m',m,'dim',len(rows),'cols',len(monos),'det',log2_abs_det(rows))
    if m==1:
      for r in rows[:4]: print('   ', ['%.1f'%log2(abs(x)) if x else '-' for x in r[:8]])
