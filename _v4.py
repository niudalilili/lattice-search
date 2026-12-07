import sys, time
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search import family_bd as FB
from lattice_search.model import Instance, score, build_matrix
from lattice_search.lattice import log2_abs_det
from lattice_search import backends

N = (1 << 511) + 12345 * (1 << 255) + 7
E = (1 << 512) - 159
def mk(d):
    X = 1 << int(round(d*log2(N))); Y = 4*isqrt(N)+1
    return Instance(N=N,e=E,delta=d,X=X,Y=Y)
print('dim  m  t   dt_det(s)  dt_lll(s)  LLL-b1(log2)  det^(1/dim)(log2)  HH-ok?')
for m,t in ((2,1),(4,1),(6,1),(8,1),(10,1),(10,2)):
    sh = FB.gen_bd_briefed(N,E,m,t)
    inst = mk(0.20)
    rows,monos = build_matrix(inst, sh)
    dim = len(rows)
    t0=time.time(); ld = log2_abs_det(rows); t1=time.time()
    t2=time.time(); R = backends.reduce_basis(rows); t3=time.time()
    b1 = sum(x*x for x in R[0])
    l2b1 = log2(b1)/2
    gh = ld/dim
    bound = m*log2(E) - 0.5*log2(dim)
    print(f'{dim:3d} {m:2d} {t:2d}  {t1-t0:8.3f}  {t3-t2:8.3f}  {l2b1:11.1f}   {gh:15.1f}   {l2b1 < bound}')
