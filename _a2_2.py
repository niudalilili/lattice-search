import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import sympy as sp

m, tau, de, s, i, j, k = sp.symbols('m tau delta s i j k', positive=True)
alpha = 1
# leading-order (dominant balances) sums
X = sp.integrate(sp.integrate((i+k)*de + k*(alpha-de) + k*sp.Rational(1,2), (i, 0, m-k)), (k, 0, m))
Y = sp.integrate(sp.integrate(k*de + (j+k)*sp.Rational(1,2) + k*(alpha-de), (j, 0, tau*m)), (k, 0, m))
Nx = sp.integrate(sp.integrate(s, (i, 0, m-k)), (k, 0, m))
Ny = sp.integrate(sp.integrate(1, (j, 0, tau*m)), (k, 0, m))
n = Nx + Ny
rate = sp.simplify((X + Y) / n / m)
print('X =', sp.simplify(X))
print('Y =', sp.simplify(Y))
print('n =', sp.simplify(n))
print('rate =', sp.simplify(rate))
print()
import itertools
best = None
for sv in (0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0):
    for tv in (0.0, 0.1, 0.2, 0.3, 0.5, 1.0):
        if s == 0 and t == 0: pass
        r = sp.simplify(rate.subs({s: sv, tau: tv}))
        # solve rate = 0 for delta
        sol = sp.solve(sp.Eq(r, 0), de)
        sols = [complex(z) for z in sol if sp.im(z) == 0]
        for z in sols:
            if z.real > 0.4 and z.real < 0.6:
                print(f's={sv} tau={tv} delta0={z.real:.4f}')
