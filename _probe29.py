import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.bound import rsa_key_poly
from lattice_search.model import Shift
from lattice_search import poly as P

def gen_v(v, N, m, t):
    f = rsa_key_poly(N)
    out=[]
    for k in range(m+1):
        fk=P.pow(f,k)
        pe=m-k
        for i in range(m-k+1):
            for j in range(t+1):
                out.append(('bx',k,i,j,Shift(P.mul_mono(fk,i,j), pe,'b')) )
        for j in range(1,t+1):
            out.append(('y',k,0,j,Shift(P.mul_mono(fk,0,j), 0,'y')))
    return out

def gen_A(v,N,m,t,a):
    f = rsa_key_poly(N)
    out=[]
    for k in range(m+1):
        fk=P.pow(f,k)
        pe=m-k
        for j in range(t+1):
            for i in range(m-k+1):
                out.append(('ax',k,i,j,Shift(P.mul_mono(fk,i,j), pe,'a')))
        for j in range(1,t+1):
            out.append(('y',k,0,j,Shift(P.mul_mono(fk,0,j), 0,'y')))
    return out

from flint import fmpz_mat
from lattice_search.model import Instance, build_matrix
N=(1<<1023)+1199*(1<<512)+0x123456789ABCDEF; e=(1<<1024)-159
def stack(names, m, t, delta):
    X = 1 << int(round(delta*log2(N))); Y = 2*isqrt(N)+1
    io = Instance(N=N,e=e,delta=delta,X=X,Y=Y)
    monos = set()
    for nm in names:
        for kind,k,i,j,s in (gen_v(e,N,m,t) if nm=='v' else gen_A(e,N,m,t,0)):
            monos |= set(s.poly)
    monos=sorted(monos); idx={mo:i for i,mo in enumerate(monos)}
    rows=[]
    for nm in names:
        for kind,k,i,j,s in (gen_v(e,N,m,t) if nm=='v' else gen_A(e,N,m,t,0)):
            r=[0]*len(monos)
            for mo,c in s.poly.items():
                r[idx[mo]] = c*(X**mo[0])*(Y**mo[1])*(e**s.e_power)
            rows.append(r)
    return rows, len(monos)

for (m,t) in ((2,1),(3,1),(3,2),(4,2)):
    for names in (['v'],['a'],['v','a'],['v','a','v','a']):
        rows,nc = stack(names,m,t,0.29)
        rank = fmpz_mat(rows).rank()
        print(f'm={m} t={t} {names} rows={len(rows)} cols={nc} rank={rank}')
