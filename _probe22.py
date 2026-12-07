import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, score, build_matrix
from lattice_search import family_bd as FB

N = (1<<1023) + 1199 * (1<<512) + 0x123456789ABCDEF
e = (1<<1024) - 159
print('X for 0.29:', (1 << int(round(0.29*log2(N)))).bit_length()-1, 'N bits', N.bit_length())
def mk(delta):
    X = 1 << int(round(delta*log2(N))); Y = 2*isqrt(N)+1
    return Instance(N=N,e=e,delta=delta,X=X,Y=Y)
for (m,t) in ((2,1),(3,2)):
    sh = FB.gen_bd(N,e,m,t)
    rows,monos = build_matrix(mk(0.29), sh)
    print('rows',len(rows),'cols',len(monos))
    # rank and column structure
    from flint import fmpz_mat
    A = fmpz_mat(rows)
    print(' rank', A.rank())
    print(' zero cols', [monos[c] for c in range(len(monos)) if all(r[c]==0 for r in rows)])
    print(' monos', monos)
    for r in rows[:4]: print('   ', ['%.0f'%log2(abs(x)) if x else '-' for x in r])
