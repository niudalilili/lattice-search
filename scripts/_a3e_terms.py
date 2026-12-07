import sys, math
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import sympy as sp
from lattice_search import family_bd, verify, instance as im
from lattice_search.model import build_matrix
x,y = sp.symbols('x y')
inst, sec = im.gen_rsa(bits=512, delta=0.16, seed=1)
k, y0 = sec.k, sec.p+sec.q
for m in (5,6):
    sh = family_bd.gen_bd(inst.N, inst.e, m=m, t=0)
    M, monos = build_matrix(inst, sh)
    polys,_ = verify._short_polys(inst, M, monos, count=8)
    hs=[sp.Poly(verify._to_sympy_expr(h,x,y),x,y) for h in polys]
    van=[i for i in range(len(hs)) if verify.check_integer_root(polys[i],k,y0)]
    g=hs[van[0]]
    for i in van[1:]: g=sp.gcd(g,hs[i])
    Pg=sp.Poly(g,x,y)
    terms=Pg.terms()
    print('m=%d deg=%d terms:' % (m, g.total_degree()))
    for (i,j),c in terms: print('   x^%d y^%d : %d' % (i,j,c))
    print()