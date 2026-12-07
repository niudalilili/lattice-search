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
print('m=3 t=0: dim', len(M), 'shifts', len(sh), 'monos', len(monos))
print('vanish per poly:', [verify.check_integer_root(h,k,y0) for h in polys])
print()
# Hypothesis: the vanishing polys are all multiples of ONE short poly; non-vanishing ones aren't.
# Check pairwise gcd among ALL polys, and whether vanishing ones form a single class
x,y = sp.symbols('x y')
for i in range(len(polys)):
    row=[]
    for j in range(len(polys)):
        if i==j: row.append('  . '); continue
        g = verify._gcd_bivariate(polys[i], polys[j])
        row.append('%3d' % (g.total_degree() if g is not None else 0))
    print('h%d gcd-deg vs others:' % i, ' '.join(row))