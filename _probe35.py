import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix, score
from lattice_search import family_bd as FB
from lattice_search.lattice import log2_abs_det

def run(N, e, m, t, d):
    X = 1 << int(round(d*log2(N))); Y = 2*isqrt(N)+1
    io = Instance(N=N,e=e,delta=d,X=X,Y=Y)
    sh=FB.gen_bd(N,e,m,t)
    rows,monos=build_matrix(io,sh)
    try:
        return ('ok', len(rows), len(monos), log2_abs_det(rows))
    except Exception as ex:
        return ('raise', len(rows), len(monos), str(ex))

print('1024:', run((1<<1023)+1199*(1<<512)+0x123456789ABCDEF, (1<<1024)-159, 3, 1, 0.29))
print('256 :', run((1<<255)+12345*(1<<127)+7, (1<<256)-159, 3, 1, 0.29))
print('256 m2t1:', run((1<<255)+12345*(1<<127)+7, (1<<256)-159, 2, 1, 0.29))
print('512 :', run((1<<511)+12345*(1<<255)+7, (1<<512)-159, 3, 1, 0.29))
