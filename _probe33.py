import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix, score
from lattice_search import family_bd as FB
from lattice_search.lattice import log2_abs_det
from flint import fmpz_mat

N = (1 << 255) + 12345 * (1 << 127) + 7
e = (1 << 256) - 159
def mk(d):
    X = 1 << int(round(d*log2(N))); Y = 2*isqrt(N)+1
    return Instance(N=N,e=e,delta=d,X=X,Y=Y)
def exact(io, sh):
    rows,monos = build_matrix(io, sh)
    if len(rows)==len(monos):
        d=fmpz_mat(rows).det(); return log2(abs(int(d))) if d else float('-inf')
    print('   RECT dim',len(rows),'cols',len(monos))
    return None
for (m,t) in ((2,0),(2,1),(3,1)):
    for d in (0.20,0.29,0.40,0.50):
        sh=FB.gen_bd(N,e,m,t); io=mk(d)
        rows,monos=build_matrix(io,sh)
        n=len(rows); ld=None
        if n==len(monos):
            dd=fmpz_mat(rows).det(); ld = log2(abs(int(dd))) if dd else float('-inf')
        else:
            S=fmpz_mat(rows).snf(); ld=sum(log2(abs(int(S[i,i]))) for i in range(n) if int(S[i,i]))
        x=log2_abs_det(rows)
        print(f'm={m} t={t} d={d} exact={ld} log2_abs_det={x}')
