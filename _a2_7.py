import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import sympy as sp
m, tau, de, s, i, j, k = sp.symbols('m tau delta s i j k', positive=True)
X = sp.integrate(sp.integrate((i+k)*de + k*(1-de) + k*sp.Rational(1,2), (i, 0, m-k)), (k, 0, m))
Y = sp.integrate(sp.integrate(k*de + (j+k)*sp.Rational(1,2) + k*(1-de), (j, 0, tau*m)), (k, 0, m))
Nx = sp.integrate(sp.integrate(1, (i, 0, m-k)), (k, 0, m))
Ny = sp.integrate(sp.integrate(1, (j, 0, tau*m)), (k, 0, m))
n = Nx + Ny
rate = sp.simplify((X + Y)/n/m)
print('canonical rate =', rate)
print()
def rate_eps(eps, tau, d):
    X0 = (2*d + 3)/12
    return (X0 - eps*d/2 + (tau*(tau+3))/4) / (0.5*(1-eps) + tau)
for e in (0.0, 0.03, 0.05, 0.1, 0.2, 0.3):
    for tv in (0.0, 0.1, 0.2, 0.3):
        print(f' eps={e:.2f} tau={tv:.2f} rate(0.29)={rate_eps(e,tv,0.29):.4f}')
    print()
