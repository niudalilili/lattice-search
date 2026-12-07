import sys, time
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix, score
from lattice_search import family_bd as FB
from flint import fmpz_mat

N = (1<<1023) + 1199 * (1<<512) + 0x123456789ABCDEF
e = (1<<1024) - 159
def mk(delta):
    X = 1 << int(round(delta*log2(N))); Y = 2*isqrt(N)+1
    return Instance(N=N,e=e,delta=delta,X=X,Y=Y)
def exact(io, sh):
    rows, monos = build_matrix(io, sh)
    if len(rows)==len(monos):
        d=fmpz_mat(rows).det(); return log2(abs(int(d))) if d else None
    S=fmpz_mat(rows).snf()
    return sum(log2(abs(int(S[i,i]))) for i in range(min(S.nrows(),S.ncols())) if int(S[i,i]))
l2=log2(N)
print('m t variant dim exact_lnN rate  rate_formula')
for m in (2,3,4,5,6,8):
  for t in (1,2,max(1,m//2)):
    for name,gen in FB.VARIANTS.items():
        sh=gen(N,e,m,t); io=mk(0.29)
        ex=exact(io,sh); dim=len(sh)
        print(f'{m} {t} {name:8s} {dim:3d} {ex/l2:8.2f} {ex/l2/dim/m:.4f} formula={FB.rate(m,t,0.29):.4f}')
