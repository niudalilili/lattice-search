import sys, itertools
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.bound import rsa_key_poly
from lattice_search import poly as P

N = 2**1024 - 917
v = rsa_key_poly(N)

def polys(m,t,lin):
    if lin: F={(1,0):N+1,(1,1):-1,(0,0):1,(0,1):1}
    else: F=v
    out=[]
    for k in range(m+1):
        Fk=P.pow(F,k)
        for i in range(m-k+1):
            if lin:
                for j in range(t+1): out.append(('v',k,i,j,P.mul_mono(Fk,i,j)))
            else:
                out.append(('x',k,i,0,P.mul_mono(Fk,i,0)))
        if lin:
            for j in range(t+1): out.append(('y',k,0,j,P.mul_mono(Fk,0,j)))
        else:
            for j in range(1,t+1): out.append(('y',k,0,j,P.mul_mono(Fk,0,j)))
    return out

def analyse(m,t,lin,delta):
    rows = polys(m,t,lin)
    monos = sorted({mo for *_,p in rows for mo in p})
    # weight under f = (x+delta) + (y-.5): lexicographic shrink = (0.5-delta, -0.5) + trending .5dx+.5dy
    # support function: phi(c)=max over monos, shrink vector gamma=(a,b)
    # we need  <mono,f> <= m  and weight(c*x^-a y^-b) < m
    # use weight c*(x+delta)*(y-.5): coeff = (i-delta)+... simpler: weight = i*logX + j*logY with logX=delta*lnN, logY=0.5*lnN, and
    # shrink direction: cost g(mono) = (0.5-delta)*i + (0.5-j)*... 
    return len(rows), len(monos), monos

for (m,t) in ((2,1),(2,2),(3,1),(3,2),(4,1),(4,2),(5,1)):
    n,c,_ = analyse(m,t,False,0.29)
    print('BD  m',m,'t',t,'dim',n,'cols',c)
    n,c,_ = analyse(m,t,True,0.29)
    print('LIN m',m,'t',t,'dim',n,'cols',c)
