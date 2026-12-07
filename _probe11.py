import sys, itertools
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, score, Shift, build_matrix
from lattice_search import poly as P
from flint import fmpz_mat

N = 2**1024 - 917
e = 2**1023 + 12345
def inst(delta):
    X = 1 << int(round(delta*log2(N))); Y = 2*isqrt(N)+1
    return Instance(N=N,e=e,delta=delta,X=X,Y=Y)
F = {(1,0):N+1, (1,1):-1, (0,0):1, (0,1):1}

for m in (1,2,3,4,5):
    sh=[]
    for k in range(m+1):
        Fk=P.pow(F,k)
        for i in range(m-k+1):
            sh.append(('v',k,i,Shift(P.mul_mono(Fk,i,0), m-k,'v')))
    # x-shifts only, dim C = (m+1)(m+2)/2
    rows,monos = build_matrix(inst(0.29), [s for *_,s in sh])
    n=len(rows)
    # rank of R x n block [A_k | B_k]
    rank = fmpz_mat(rows).rank()
    # check: true lattice generates exactly the module with monomials (i+k, k)?
    print(f'm={m} C={n} cols={len(monos)} rank={rank}')
    R = m+1
    # try all subsets of monomials of size n to be diagonal, count nonsingular
    good=[]
    monos_l = monos
    import itertools
    if len(monos)<=16:
        for sub in itertools.combinations(range(len(monos_l)), n):
            sel=[[r[c] for c in sub] for r in rows]
            if fmpz_mat(sel).det()!=0:
                good.append(sub)
        print('   nonzero-diagonal subsets:', len(good))
        for sub in good:
            print('     ', [monos_l[c] for c in sub])
