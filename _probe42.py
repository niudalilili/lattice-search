import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix, score
from lattice_search import family_bd as FB
from lattice_search.lattice import log2_abs_det

def mk(N,e,d):
    X = 1 << int(round(d*log2(N))); Y = 2*isqrt(N)+1
    return Instance(N=N,e=e,delta=d,X=X,Y=Y)
cases = {
 '1024 m3t1': ((1<<1023)+1199*(1<<512)+0x123456789ABCDEF, (1<<1024)-159, 3,1),
 '512  m3t1': ((1<<511)+12345*(1<<255)+7, (1<<512)-159, 3,1),
 '512  m4t2': ((1<<511)+12345*(1<<255)+7, (1<<512)-159, 4,2),
 '256  m3t1': ((1<<255)+12345*(1<<127)+7, (1<<256)-159, 3,1),
}
for name,(N,e,m,t) in cases.items():
    rows,_ = build_matrix(mk(N,e,0.29), FB.gen_bd(N,e,m,t))
    try:
        r = log2_abs_det(rows); s = score(mk(N,e,0.29), FB.gen_bd(N,e,m,t), m=m)
        print(name, 'det=', r, 'score.margin=', s.margin, 'ok=', s.ok)
    except Exception as ex:
        print(name, 'RAISED', type(ex).__name__, ex)
