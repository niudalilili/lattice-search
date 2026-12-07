import sys, itertools
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.bound import rsa_key_poly
from lattice_search import poly as P
from lattice_search.model import Instance, build_matrix, Shift
from flint import fmpz_mat

N = 2**1024 - 917
e = 2**1023 + 12345
v = rsa_key_poly(N)
def inst(delta):
    X = 1 << int(round(delta*log2(N))); Y = 2*isqrt(N)+1
    return Instance(N=N,e=e,delta=delta,X=X,Y=Y)

def polys(m,t):
    out=[]
    for k in range(m+1):
        fk=P.pow(v,k)
        for i in range(m-k+1):
            out.append(Shift(P.mul_mono(fk,i,0), m-k,'x'))
        for j in range(1,t+1):
            out.append(Shift(P.mul_mono(fk,0,j), 0,'y'))
    return out

logN = log2(N)
for (m,t) in ((2,1),(2,2),(3,1)):
    sh = polys(m,t)
    rows, monos = build_matrix(inst(0.29), sh)
    n=len(rows); c=len(monos)
    best=None
    for sub in itertools.combinations(range(c), n):
        sel=[[r[j] for j in sub] for r in rows]
        d=fmpz_mat(sel).det()
        if d:
            lb=d.bit_length()
            if best is None or lb<best[0]: best=(lb,sub)
    lb, sub = best
    print('m=',m,'t=',t,'dim=',n,'log2det=',lb)
    print('   chosen:', [monos[j] for j in sub])
    for ri,r in enumerate(rows):
        supp=[monos[j] for j in range(c) if r[j]]
        print('   row',ri,sh[ri].tag,'support',supp)
