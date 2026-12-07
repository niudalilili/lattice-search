import sys, time
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix, score
from lattice_search import family_bd as FB
from lattice_search import backends
from lattice_search.lattice import log2_abs_det
from flint import fmpz_mat

N = (1<<1023) + 1199 * (1<<512) + 0x123456789ABCDEF
e = (1<<1024) - 159
def mk(delta):
    X = 1 << int(round(delta*log2(N))); Y = 2*isqrt(N)+1
    return Instance(N=N,e=e,delta=delta,X=X,Y=Y)
def exact(io, sh):
    rows, monos = build_matrix(io, sh)
    S=fmpz_mat(rows).snf()
    return sum(log2(abs(int(S[i,i]))) for i in range(min(S.nrows(),S.ncols())) if int(S[i,i]))
l2=log2(N)
for (m,t) in ((3,1),(4,2)):
  sh=FB.gen_bd(N,e,m,t)
  for delta in (0.20,0.22,0.24,0.26,0.28,0.29,0.30,0.33,0.36):
    io=mk(delta); rows,monos=build_matrix(io,sh)
    beta=exact(io,sh)/l2; dim=len(rows)
    rate=beta/dim/m
    # HH with LLL constant 2^((dim-1)/4): rhs = m*log2 e - .5log2 n ; but our rate uses correct alpha -> recompute equivalently
    margin = m*l2*l2 if False else 0
    crit = (m*l2 - (beta/dim)*l2 - (dim-1)/4*1.0 - 0.5*log2(dim))
    # margin in log2 units: if crit>0 then dim*alpha*m/l2 > beta/l2 required -> delta_max = crit/(dim*1)
    dmax = crit/dim
    print(f'm={m} t={t} delta={delta} beta/lnN={beta:.2f} rate={rate:.4f} implied_delta_max={dmax:.4f}')
