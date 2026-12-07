import sys, time, itertools
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, score, build_matrix
from lattice_search import family_bd as FB
from flint import fmpz_mat

# deterministic synthetic 1024-bit-looking instance (N odd, e ~ N)
N = (1<<1023) + 1199 * (1<<512) + 0x123456789ABCDEF
e = (1<<1024) - 159
def inst(delta):
    X = 1 << int(round(delta*log2(N))); Y = 2*isqrt(N)+1
    return Instance(N=N,e=e,delta=delta,X=X,Y=Y)

def exact_log2det(inst_obj, shifts):
    rows, monos = build_matrix(inst_obj, shifts)
    if len(rows) == len(monos):
        A = fmpz_mat(rows)
        d = A.det()
        if d == 0: return None
        return log2(abs(int(d)))
    S = fmpz_mat(rows).snf()
    tot = 0
    for i in range(min(S.nrows(), S.ncols())):
        v = abs(int(S[i,i]))
        if v: tot += log2(v)
    return tot

for (m,t) in ((2,1),(3,1),(3,2),(4,1),(4,2),(5,2)):
    for delta in (0.25, 0.29):
        sh = FB.gen_bd(N, e, m, t)
        ld = exact_log2det(inst(delta), sh)
        s = score(inst(delta), sh, m=m)
        print(f'm={m} t={t} delta={delta} dim={s.dim} exact_log2det={ld:.1f} score.log2det={s.log2_det:.1f} margin={s.margin:+.1f} ok={s.ok}')
