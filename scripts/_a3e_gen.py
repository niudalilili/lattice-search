import sys, math
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import sympy as sp
from lattice_search import family_bd, verify, instance as im
from lattice_search.model import build_matrix
x,y=sp.symbols('x y')

def iroot(z, k):
    if z<=0: return None
    r=int(round(z**(1.0/k)))
    for c in range(max(1,r-2), r+3):
        if c**k==z: return c
    return None

inst, sec = im.gen_rsa(bits=512, delta=0.16, seed=1)
k, y0 = sec.k, sec.p+sec.q
for m in (3,4,5,6,7,8):
    sh = family_bd.gen_bd(inst.N, inst.e, m=m, t=0)
    M, monos = build_matrix(inst, sh)
    polys,_ = verify._short_polys(inst, M, monos, count=8)
    hs=[sp.Poly(verify._to_sympy_expr(h,x,y),x,y) for h in polys]
    van=[i for i in range(len(hs)) if verify.check_integer_root(polys[i],k,y0)]
    g=hs[van[0]]
    for i in van[1:]: g=sp.gcd(g,hs[i])
    Pg=sp.Poly(g,x,y); p=Pg.total_degree()//2
    c_pp=int(Pg.coeff_monomial(x**p*y**p))
    c_xp=int(Pg.coeff_monomial(x**p))
    alpha= iroot(abs(c_pp), p)
    beta = iroot(abs(c_xp), p)
    msg='m=%d p=%d alpha=%s beta=%s' % (m,p,alpha,beta)
    if alpha and beta:
        cands=[((sign_b*(beta)+1)//sign_a*alpha) for sign_a in (1,-1) for sign_b in (1,-1)]
        hit=None
        for sa in (1,-1):
            for sb in (1,-1):
                A=sa*alpha; B=sb*beta
                if A and (B+1)%A==0:
                    v=(B+1)//A
                    f=verify.factors_from_sum(inst, v)
                    if f is not None: hit=(v,f)
        msg += ' -> y0hit=%s' % (hit[0]==y0 if hit else False)
    print(msg)