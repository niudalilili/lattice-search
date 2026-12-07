import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import sympy as sp
from lattice_search import family_bd, verify, instance as im
from lattice_search.model import build_matrix
inst, sec = im.gen_rsa(bits=256, delta=0.14, seed=1)
sh = family_bd.gen_bd(inst.N, inst.e, m=3, t=0)
M, monos = build_matrix(inst, sh)
polys,_ = verify._short_polys(inst, M, monos, count=10)
x,y = sp.symbols('x y')
hs=[sp.Poly(verify._to_sympy_expr(h,x,y),x,y) for h in polys]
g=hs[0]
for h in hs[1:]: g=sp.gcd(g,h)
print('ALL 10 gcd total_degree =', g.total_degree(), '(constant -> useless as a set)')
import itertools
print('subset gcd degrees (all pairs/triples of first 6):')
from collections import Counter
c=Counter()
for r in (2,3,4,6):
    for comb in itertools.combinations(range(6), r):
        gg=hs[comb[0]]
        for i in comb[1:]: gg=sp.gcd(gg,hs[i])
        c[(r, gg.total_degree())]+=1
for k in sorted(c): print('   size=%d gcd_deg=%d  count=%d' % (k[0],k[1],c[k]))