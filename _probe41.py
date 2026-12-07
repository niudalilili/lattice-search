import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix
from lattice_search import family_bd as FB
from lattice_search.lattice import log2_abs_det

def mk(N,e,d):
    X = 1 << int(round(d*log2(N))); Y = 2*isqrt(N)+1
    return Instance(N=N,e=e,delta=d,X=X,Y=Y)
N256 = (1 << 255) + 12345 * (1 << 127) + 7
E256 = (1 << 256) - 159
for dd in (0.25,0.29,0.33,0.4):
    for (m,t) in ((2,1),(3,1),(3,2)):
        rows,_ = build_matrix(mk(N256,E256,dd), FB.gen_bd(N256,E256,m,t))
        try:
            r = log2_abs_det(rows)
        except Exception as ex:
            r = type(ex).__name__
        print(f'd={dd} m={m} t={t} -> {r}')
