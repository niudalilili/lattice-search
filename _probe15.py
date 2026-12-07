import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import sqrt, log2, isqrt

def v_lead(m, delta):
    # sum over x-shifts of K'=(i+k) at columns (K,K), k<=m; K' ranges k..m
    tot=0
    for k in range(m+1):
        tot += (m-k+1)*k
    return tot*delta + tot*(1-delta)

def rate(m, t, delta):
    V = v_lead(m,delta)
    R = m+1
    n = R*(m+2)/2 + R*t
    c = (1-delta)*(m+1)*t/2
    # y block: sum_{k=0..m} k(j/2)=m(m+1)/4 per unit j -> but we weighted y by j/2 already
    yy = sum(kmax*0 for kmax in [0])
    Yv = (m+1)*m/4 * 1.0   # sum_{k=0..m} k * (1/2) = m(m+1)/4
    # yv[j] = <j, lead> = sum_k k(j/2) = m(m+1)j/4
    D = V + R*t*m*(1-delta) + R*t*(delta+0.5) + R*m*(m+1)/4
    return D/n, D/n/m, n

for m in (2,3,4,5,6,8,10,20,40):
    for delta in (0.26,0.27,0.28,0.29,0.30):
        best = max(((rate(m,t,delta)[1], t) for t in range(0,m+1)))
        print(f'm={m:3d} delta={delta} best_rate={best[0]:.4f} t={best[1]}', end='   ')
    print()
print()
print('asymptotic target (m->inf):', 1-1/sqrt(2))
