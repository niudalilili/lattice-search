import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import sympy as sp
from lattice_search import family_bd, verify, instance as im
from lattice_search.model import build_matrix
x,y = sp.symbols('x y')
for m in (3,4,5,6,7,8):
    inst, sec = im.gen_rsa(bits=512, delta=0.16, seed=1)
    k, y0 = sec.k, sec.p+sec.q
    sh = family_bd.gen_bd(inst.N, inst.e, m=m, t=0)
    M, monos = build_matrix(inst, sh)
    polys,_ = verify._short_polys(inst, M, monos, count=8)
    hs=[sp.Poly(verify._to_sympy_expr(h,x,y),x,y) for h in polys]
    van=[i for i in range(len(hs)) if verify.check_integer_root(polys[i],k,y0)]
    g=hs[van[0]]
    for i in van[1:]: g=sp.gcd(g,hs[i])
    fac=sp.factor(g.as_expr())
    # count multiplicity
    p=0
    base=sp.factor(g.as_expr())
    try:
        sq=g
        pp=0
        while sq.total_degree()>1 and pp<12:
            # try integer p-th root
            found=False
            for q in range(2, p+3):
                pass
            break
    except Exception: pass
    # simpler: divide by L repeatedly
    L = None
    for (i,j),c in sp.Poly(g,x,y).terms():
        pass
    alpha_c = int(sp.Poly(g,x,y).coeff_monomial(x*x*y*y)) if g.total_degree()>=4 else 0
    # extract alpha from the leading y*x term
    Pg=sp.Poly(g,x,y)
    # find L: take square/cube root by repeated exact division test
    deg=g.total_degree()
    print('m=%d dim=%d vanish=%d gcddeg=%d' % (m, len(M), len(van), deg))