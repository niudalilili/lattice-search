import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, score, build_matrix
from lattice_search import family_bd as FB
from flint import fmpz_mat

N = (1<<1023) + 1199 * (1<<512) + 0x123456789ABCDEF
e = (1<<1024) - 159
def mk(delta):
    X = 1 << int(round(delta*log2(N))); Y = 2*isqrt(N)+1
    return Instance(N=N,e=e,delta=delta,X=X,Y=Y)
for delta in (0.25,0.29,0.30,0.35,0.40,0.45,0.50):
    sh = FB.gen_bd(N,e,2,1)
    rows,monos = build_matrix(mk(delta), sh)
    d = fmpz_mat(rows).det()
    ld = log2(abs(int(d)))
    r, c = len(rows), len(monos)
    l2 = log2(N)
    print(f'delta={delta} exact={ld:.1f} = {ld/l2:.4f} lnN   dim={r}  beta={ld/l2/r:.4f}')
