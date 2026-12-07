import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import sympy as sp
from lattice_search import family_bd, verify, instance as im
from lattice_search.model import build_matrix

def probe(bits, delta, m, t=0, seed=1, count=8):
    inst, sec = im.gen_rsa(bits=bits, delta=delta, seed=seed)
    k, y0 = sec.k, sec.p+sec.q
    sh = family_bd.gen_bd(inst.N, inst.e, m=m, t=t)
    M, monos = build_matrix(inst, sh)
    polys,_ = verify._short_polys(inst, M, monos, count=count)
    x,y = sp.symbols('x y')
    hs=[sp.Poly(verify._to_sympy_expr(h,x,y),x,y) for h in polys]
    van=[i for i in range(len(hs)) if verify.check_integer_root(polys[i],k,y0)]
    print('m=%d d=%.2f dim=%d npolys=%d vanish=%s' % (m, delta, len(M), len(hs), van))
    if len(van)>=2:
        g=hs[van[0]]
        for i in van[1:]: g=sp.gcd(g,hs[i])
        print('   vanishing-subset gcd degree =', g.total_degree())
        fac = sp.factor(g.as_expr())
        s = str(fac)
        print('   factored:', s[:300])
    return polys, hs, van, inst, sec

for m in (3,4,5,6):
    probe(512, 0.16, m)
    print()