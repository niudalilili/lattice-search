import sys, math
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import sympy as sp
from lattice_search import family_bd, verify, instance as im
from lattice_search.model import build_matrix

inst, sec = im.gen_rsa(bits=256, delta=0.14, seed=1)
N, e, k, y0 = inst.N, inst.e, sec.k, sec.p + sec.q
sh = family_bd.gen_bd(N, e, m=3, t=0)
M, monos = build_matrix(inst, sh)
polys,_ = verify._short_polys(inst, M, monos, count=10)
x,y = sp.symbols('x y')
hs = [sp.Poly(verify._to_sympy_expr(h,x,y), x, y) for h in polys]
alpha, beta = 13389370607, 7321957962167977539379152589617383624308056191349
L = alpha*x*y - beta*x - alpha
print('alpha == k?', alpha == k)
print('L = k*(x*y - (beta/k)*x - 1);  beta/alpha =', beta/alpha)
print('true y0 =', y0)
print()
print('h3 / L =', sp.simplify(hs[3].as_expr()/L))
print('h1 / L =', sp.simplify(hs[1].as_expr()/L))
print()
# L(k,y0)=0: alpha*k*y0 - beta*k - alpha = k^2*y0 - beta*k - k = k*(k*y0 - beta - 1) = 0
print('k*y0 - beta - 1 =', k*y0 - beta - 1, '  ==0?', k*y0-beta-1==0)
print('=> y0 = (beta+1)/k, and alpha == k, so y0 = (beta+1)/alpha  <-- confirms my formula')