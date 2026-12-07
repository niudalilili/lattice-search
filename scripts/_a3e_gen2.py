import sys, math
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import sympy as sp
from lattice_search import family_bd, verify, instance as im
from lattice_search.model import build_matrix
x,y=sp.symbols('x y')

def iroot_exact(z, k):
    """exact k-th root via integer bisection; None if not a perfect power"""
    if z <= 0: return None
    if k == 1: return z
    lo, hi = 1, 1
    while hi**k < z: hi *= 2
    while lo < hi:
        mid = (lo+hi)//2
        v = mid**k
        if v < z: lo = mid+1
        elif v > z: hi = mid
        else: return mid
    return None

inst, sec = im.gen_rsa(bits=512, delta=0.16, seed=1)
k_, y0 = sec.k, sec.p+sec.q
for m in (3,4,5,6,7,8):
    sh = family_bd.gen_bd(inst.N, inst.e, m=m, t=0)
    M, monos = build_matrix(inst, sh)
    polys,_ = verify._short_polys(inst, M, monos, count=8)
    hs=[sp.Poly(verify._to_sympy_expr(h,x,y),x,y) for h in polys]
    van=[i for i in range(len(hs)) if verify.check_integer_root(polys[i],k_,y0)]
    g=hs[van[0]]
    for i in van[1:]: g=sp.gcd(g,hs[i])
    Pg=sp.Poly(g,x,y); p=Pg.total_degree()//2
    c_pp=int(Pg.coeff_monomial(x**p*y**p)); c_xp=int(Pg.coeff_monomial(x**p))
    alpha=iroot_exact(abs(c_pp), p); beta=iroot_exact(abs(c_xp), p)
    hit=None
    if alpha and beta:
        for sa in (1,-1):
            for sb in (1,-1):
                A=sa*alpha; B=sb*beta
                if A and (B+1)%A==0:
                    v=(B+1)//A
                    if verify.factors_from_sum(inst, v) is not None: hit=v
    print('m=%d p=%d alpha=%s beta=%s  y0hit=%s' % (m,p,alpha,beta, hit==y0 if hit else False))