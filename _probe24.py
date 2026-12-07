import sys, time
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
def exact_log2det(io, shifts):
    rows, monos = build_matrix(io, shifts)
    if len(rows) == len(monos):
        d = fmpz_mat(rows).det()
        return None if d == 0 else log2(abs(int(d)))
    S = fmpz_mat(rows).snf()
    return sum(log2(abs(int(S[i,i]))) for i in range(min(S.nrows(), S.ncols())) if int(S[i,i]))

l2 = log2(N)
for (m,t) in ((2,1),(3,1),(3,2),(4,1),(4,2),(5,2),(6,2),(8,3)):
    sh = FB.gen_bd(N,e,m,t)
    io = mk(0.29)
    rows,_ = build_matrix(io, sh)
    rm = sum(max((log2(abs(x)) for x in r if x), default=0) for r in rows)
    ex = exact_log2det(io, sh)
    dim=len(rows)
    print(f'm={m} t={t} dim={dim} rowmax/lnN={rm/l2:.2f} rate_rowmax={rm/l2/dim/m:.4f} exact/lnN={ex/l2:.2f} rate_exact={ex/l2/dim/m:.4f}')
