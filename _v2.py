import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt, log
from lattice_search import bd_det as BD
from lattice_search import family_bd as FB
from lattice_search.model import Instance, score, build_matrix
from lattice_search.lattice import log2_abs_det

N = (1 << 511) + 12345 * (1 << 255) + 7
E = (1 << 512) - 159
def mk(d):
    X = 1 << int(round(d*log2(N))); Y = 4*isqrt(N)+1
    return Instance(N=N,e=E,delta=d,X=X,Y=Y)
def fitted_delta_max(m, t, deltas=(0.10, 0.20, 0.30, 0.40)):
    pts=[]
    for d in deltas:
        sh = FB.gen_bd_briefed(N,E,m,t)
        rows,monos = build_matrix(mk(d), sh)
        pts.append((d, log2_abs_det(rows)))
    a, b = pts[0][1], pts[-1][1]
    dd = pts[-1][0]-pts[0][0]
    slope = (b-a)/dd
    dim = FB.bd_dim(m,t)
    # margin = m*log2e - .5log2(dim) - [det/dim + (dim-1)/4] = 0
    target = m*log2(E) - 0.5*log2(dim) - (dim-1)/4.0
    d0 = pts[0][0] + (target - a)/slope
    return d0, slope, dim
print('512-bit, exact FLINT det, canonical family vs bd_det analytic:')
print('m   t   dim   delta_max(exact-fit)   delta_max(bd_det)   slope bit/delta')
for m in (2,3,4,5,6,7,8,10):
    t = 1
    d0, sl, dim = fitted_delta_max(m, t)
    an = BD.delta_max(float(512), float(512), m, t)
    print(f'{m:2d}  {t:2d}  {dim:3d}   {d0:.4f}                {an:.4f}             {sl:.1f}')
