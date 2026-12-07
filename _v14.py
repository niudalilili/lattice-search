import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix
from lattice_search import family_bd as FB, bd_det as BD
from lattice_search.lattice import log2_abs_det
N512=(1<<511)+12345*(1<<255)+7; E512=(1<<512)-159
def mk(d):
    return Instance(N=N512,e=E512,delta=d,X=1<<int(round(d*log2(N512))),Y=4*isqrt(N512)+1)
for m in (2,4,6):
  for t in (0,1):
    dim=FB.bd_dim(m,t)
    need=(m*log2(E512)-0.5*log2(dim)-(dim-1)/4)*dim
    lo,hi=0.10,0.45
    for _ in range(40):
        mid=(lo+hi)/2
        ex=log2_abs_det(build_matrix(mk(mid), FB.gen_bd_briefed(N512,E512,m,t))[0])
        if ex < need: lo=mid
        else: hi=mid
    print(f'm={m} t={t} dim={dim} exact-bs={lo:.4f} analytic={BD.delta_max(log2(N512),log2(E512),m,t):.4f}')
