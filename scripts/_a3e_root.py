import sys, math
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import sympy as sp
from lattice_search import family_bd, verify, instance as im
from lattice_search.model import build_matrix
x,y = sp.symbols('x y')

def y0_from_g(g, inst):
    P=sp.Poly(g,x,y)
    a_xy2=int(P.coeff_monomial(x*x*y*y))
    a_x2=int(P.coeff_monomial(x*x))
    if not a_xy2 or not a_x2: return None,'no pure terms'
    p=round(P.total_degree()/2)
    # alpha^p = |a_xy2| ; beta^p = |a_x2|
    def ip(Z, k):
        r=round(Z**(1.0/k)); 
        for c in (r-2,r-1,r,r+1,r+2):
            if c>0 and c**k==Z: return c
        return None
    ap=ip(abs(a_xy2), p); bp=ip(abs(a_x2), p)
    return (p, ap, bp), None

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
    info,err = y0_from_g(g, inst)
    if err: print('m=%d %s'%(m,err)); continue
    p,ap,bp = info
    print('m=%d gcddeg=%d p=%d alpha=%s beta_ok=%s' % (m, g.total_degree(), p, ap, bp is not None))
    if ap and bp:
        for ac in (ap,-ap):
            for bc in (bp,-bp):
                if ac and (bc+1)%ac==0:
                    cand=(bc+1)//ac
                    print('     cand y0 == true?', cand==y0)
                    break