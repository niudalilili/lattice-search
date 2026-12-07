import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search import bd_det as BD
from lattice_search import family_bd as FB
from lattice_search.model import Instance, score, build_matrix
from lattice_search.lattice import log2_abs_det

bits = 512
N = (1 << 511) + 12345 * (1 << 255) + 7
E = (1 << 512) - 159
def mk(d):
    X = 1 << int(round(d*log2(N))); Y = 4*isqrt(N)+1
    return Instance(N=N,e=E,delta=d,X=X,Y=Y)
print('512-bit exact FLINT det, canonical family, t=1:')
print('m  dim  det@0.10        det@0.20        slope      analytic_slope  dmax_fit  dmax_bd_det')
for m in (2,3,4,5,6,8,10):
    t=1
    sh = FB.gen_bd_briefed(N,E,m,t)
    d1 = log2_abs_det(build_matrix(mk(0.10), sh)[0])
    d2 = log2_abs_det(build_matrix(mk(0.20), sh)[0])
    slope = (d2-d1)/0.10
    an1 = BD.log2_det(log2(N), log2(E), 0.10, m, t)
    an2 = BD.log2_det(log2(N), log2(E), 0.20, m, t)
    aslope = (an2-an1)/0.10
    print(f'{m:2d} {FB.bd_dim(m,t):3d}  {d1:12.1f}  {d2:12.1f}  {slope:9.0f}   {aslope:9.0f}      {BD.delta_max(float(bits),float(bits),m,t):.4f}')
