import sys, time
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix, score
from lattice_search import family_bd as FB
from lattice_search.lattice import log2_abs_det

N1024 = (1 << 1023) + 1199 * (1 << 512) + 0x123456789ABCDEF
E1024 = (1 << 1024) - 159
def mk(N,e,d):
    X = 1 << int(round(d*log2(N))); Y = 2*isqrt(N)+1
    return Instance(N=N,e=e,delta=d,X=X,Y=Y)
print('dual family check: rows vs cols, delta=0.29')
for m in range(2,8):
    for t in range(1, min(m,4)+1):
        sh = FB.gen_bd_dual(N1024,E1024,m,t)
        rows, monos = build_matrix(mk(N1024,E1024,0.29), sh)
        n=len(rows); c=len(monos)
        extra = c-n
        sched = [2]*(m//2+1) + [1]*(m-(m//2))
        pass
        print(f'm={m} t={t} rows={n} cols={c} extra={extra}  sched(m//2+1 ones)={[2]*(m//2+1)+[1]*(m-m//2)}')
