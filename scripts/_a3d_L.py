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
L = 13389370607*x*y - 7321957962167977539379152589617383624308056191349*x - 13389370607
print('Is every vanishing h_i divisible by L?')
for i in range(6):
    q, r = sp.div(hs[i].as_expr(), L, x)
    print('  h%d divisible=%s  quotient deg=%s' % (i, sp.simplify(r)==0, sp.Poly(q, x, y).total_degree() if sp.simplify(r)==0 else '-'))
print()
print('Is L itself = k*(e*x*y - ...)? compare L/e etc.')
print('  alpha = 13389370607, k =', k, ' alpha/k =', 13389370607/k)
print('  e =', e)