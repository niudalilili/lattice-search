import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix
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
for (m,t) in ((2,1),(4,1),(4,2),(6,2)):
    row=[]
    for delta in (0.24,0.27,0.29,0.32):
        sh=FB.gen_bd(N,e,m,t); io=mk(delta)
        ex=exact(io,sh); dim=len(sh)
        rate=ex/l2/dim/m if ex else float('nan')
        sh2=FB.gen_bd(N,e,m,0); io2=mk(delta); ex2=exact(io2,sh2); dim2=len(sh2)
        rate2=ex2/l2/dim2/m if ex2 else float('nan')
        row.append(f'{delta}:{rate:.3f}/{rate2:.3f}')
    print(f'm={m} t={t} ' + '  '.join(row))
