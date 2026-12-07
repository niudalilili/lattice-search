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
print('Do h0..h5 share ONE common factor? gcd over the whole vanishing subset:')
g = hs[0]
for i in range(1,6):
    g = sp.gcd(g, hs[i])
print('  subset gcd (h0..h5) total_degree =', g.total_degree())
print('  factored:', sp.factor(g.as_expr()))
print()
print('Individual degrees of h0..h5:', [h.total_degree() for h in hs[:6]])
print('Non-vanishing h6..h9 degrees:', [h.total_degree() for h in hs[6:]])
print()
# Is each vanishing poly = (some poly) * (a factor)? Check ratio h_i / h_0 as rational function
for i in range(1,6):
    q = sp.cancel(hs[i].as_expr()/hs[0].as_expr())
    print('  h%d/h0 =' % i, sp.simplify(q) if str(q).count('x')<4 else '(complex ratio)')