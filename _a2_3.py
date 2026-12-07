import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import sympy as sp
from math import sqrt
m, tau, de, s = sp.symbols('m tau delta s', positive=True)
X = sp.Rational(1,12)*2*de*m**3 + sp.Rational(1,12)*3*m**3
Y = sp.Rational(1,4)*m**3*tau*(tau+3)
n = m**2*(s/2 + tau)
rate = sp.simplify((X+Y)/n/m)
print('rate =', rate)
for sv in (0.0, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0):
    row=[]
    best=None
    for k in range(0, 61):
        tv = k/60.0*2.0
        r = rate.subs({s: sv, tau: tv})
        sol = sp.solve(sp.Eq(r, 0), de)
        real = [complex(z).real for z in sol if abs(sp.im(z))<1e-9]
        if real:
            d0 = max(real)
            if best is None or d0 > best[1]: best = (tv, d0)
    print(f's={sv}: best delta0={best[1]:.4f} at tau={best[0]:.3f}')
print('target', 1-1/sqrt(2))
