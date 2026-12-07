import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import sqrt

def D_over_lnN(m, t, delta):
    V=0
    for k in range(m+1):
        i2 = m-k
        V += ((i2+1)*(i2+2)//2)*(k+delta*m)
    R=m+1
    Y = R*(m*(m+1)/4) + R*t*(delta+0.5) + R*t*m*(1-delta)
    return V + Y

def dim(m,t): return (m+1)*(m+2)//2 + (m+1)*t

def check(m,t,delta):
    n=dim(m,t); D=D_over_lnN(m,t,delta)
    return D/n/m, n, D/(m*m)

for m in (2,3,4):
    for t in (1,2):
        r,n,r2 = check(m,t,0.29)
        print('m',m,'t',t,'dim',n,'rate/lnN/m',round(r,4),'D/m^2',round(r2,4))
