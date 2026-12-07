import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import sqrt

def v_lead(m, delta):
    tot=0
    for k in range(m+1): tot += (m-k+1)*k
    return tot*delta + tot*(1-delta)

def D_over_lnN(m,t,delta):
    R=m+1
    V = v_lead(m,delta)
    Ybase = R*m*(m+1)/4
    Ytail = sum(R*(delta+0.5) + R*k*(1-delta) for k in range(1,t+1))
    return V + Ybase + Ytail

def dim(m,t): return (m+1)*(m+2)//2 + (m+1)*t

for m in (2,3,4,5,10,20,40,80):
    out=[]
    for delta in (0.27,0.28,0.29,0.30):
        best=max((D_over_lnN(m,t,delta)/dim(m,t)/m, t) for t in range(0,m+1))
        out.append(f'{delta}:{best[0]:.4f}(t={best[1]})')
    print(f'm={m:3d}', ' ~ '.join(out))
print('target', 1-1/sqrt(2))
