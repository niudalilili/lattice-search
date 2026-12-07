import sys, itertools
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.bound import rsa_key_poly
from lattice_search import poly as P
from lattice_search.model import Instance, build_matrix, score, Shift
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

def best_subset(m,t,delta):
    sh = polys(m,t)
    rows, monos = build_matrix(inst(delta), sh)
    n = len(rows); c = len(monos)
    best=None
    for sub in itertools.combinations(range(c), n):
        sel=[[r[j] for j in sub] for r in rows]
        A=fmpz_mat(sel)
        d=A.det()
        if d:
            import math
            ld = float(2.0**( math.log2(abs(d)) if abs(d)<2**3000 else 0 ) ) if False else None
            best = (sub, d) if best is None else best
            return (sub, d, rows, monos)
    return None

def minsubset(m,t,delta):
    sh = polys(m,t)
    rows, monos = build_matrix(inst(delta), sh)
    n=len(rows); c=len(monos)
    bestv=None; bestsub=None
    for sub in itertools.combinations(range(c), n):
        sel=[[r[j] for j in sub] for r in rows]
        A=fmpz_mat(sel)
        d=A.det()
        if d:
            lb = d.bit_length()
            if bestv is None or lb<bestv: bestv, bestsub = lb, sub
    return bestv, [monos[j] for j in bestsub]

M = 1
logN = log2(N)
for m in (2,3,4):
  for t in (0,1,2):
    r = minsubset(m,t,0.29)
    if r[0] is None: print('m',m,'t',t,'SINGULAR'); continue
    lb, sub = r
    # nominal: sum over rows of lead weight (i+k)*delta + 0*j... use (i+k)*delta
    nom = 0.0
    sh = polys(m,t)
    for s in sh:
        lead = max(s.poly)  # lexicographic max monomial
        i,j = lead
        nom += i*0.29 + j*0.5
    print(f'm={m} t={t} dim={len(sh)} exact_log2det={lb:.1f} nominal={nom*logN:.1f} ratio={(lb/logN):.4f} nom/lnN={nom:.4f}')
