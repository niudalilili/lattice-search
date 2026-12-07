import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix
from lattice_search import family_bd as FB
from lattice_search.lattice import log2_abs_det
N512=(1<<511)+12345*(1<<255)+7; E512=(1<<512)-159
def mk(d):
    return Instance(N=N512,e=E512,delta=d,X=1<<int(round(d*log2(N512))),Y=4*isqrt(N512)+1)
for (m,t) in ((2,0),(2,1)):
  print('m,t',m,t)
  for i in range(110,130,1):
    d=i/511.0
    ex=log2_abs_det(build_matrix(mk(d), FB.gen_bd_briefed(N512,E512,m,t))[0])
    print(f'  Xbits={i} d={d:.4f} det={ex:.1f}')
