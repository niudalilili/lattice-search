import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search import bd_det as BD
from lattice_search import family_bd as FB
from lattice_search.model import Instance, score, build_matrix
from lattice_search.lattice import log2_abs_det

N = (1 << 1023) + 1199 * (1 << 512) + 0x123456789ABCDEF
E = (1 << 1024) - 159
def mk(d):
    X = 1 << int(round(d*log2(N))); Y = 4*isqrt(N)+1
    return Instance(N=N,e=E,delta=d,X=X,Y=Y)
print('bd_det analytic vs FLINT exact, delta=0.29, 1024-bit, canonical(briefed) family:')
for m in (2,3,4,5,6):
    for t in (0,1,2):
        sh = FB.gen_bd_briefed(N,E,m,t)
        rows, monos = build_matrix(mk(0.29), sh)
        if len(rows)!=len(monos): print('  NOT SQUARE', m,t); continue
        exact = log2_abs_det(rows)
        an = BD.log2_det(log2(N), log2(E), 0.29, m, t)
        sc = score(mk(0.29), sh, m=m)
        print(f'  m={m} t={t} dim={len(rows):3d} exact={exact:12.2f} analytic={an:12.2f} diff={exact-an:+8.2f} margin={sc.margin:+9.1f}')
