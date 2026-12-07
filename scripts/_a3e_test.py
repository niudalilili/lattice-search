import sys, math
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import sympy as sp
from lattice_search import family_bd, verify, instance as im, experiment, bound
from lattice_search.model import build_matrix
x,y=sp.symbols('x y')
print('m  delta  dim  margin  gcd_deg  recovered')
for m in (3,4,5,6,7,8):
    for delta in (0.20,0.25):
        inst, sec = im.gen_rsa(bits=512, delta=delta, seed=1)
        k_, y0 = sec.k, sec.p+sec.q
        sh = family_bd.gen_bd(inst.N, inst.e, m=m, t=0)
        M, monos = build_matrix(inst, sh)
        ld = experiment.manual_log2_abs_det(M, monos)
        c = bound.SuccessCondition(len(M), ld, inst.log2_e, m)
        polys,_ = verify._short_polys(inst, M, monos, count=8)
        hs=[sp.Poly(verify._to_sympy_expr(h,x,y),x,y) for h in polys]
        van=[i for i in range(len(hs)) if verify.check_integer_root(polys[i],k_,y0)]
        gd=None
        if len(van)>=2:
            g=hs[van[0]]
            for i in van[1:]: g=sp.gcd(g,hs[i])
            gd=g.total_degree()
        r = verify.recover_factors(inst, M, monos, count=8)
        ok = r is not None and {r[0],r[1]}=={sec.p,sec.q}
        print('%d  %.2f  %3d  %+8.2f  %5s  %s' % (m, delta, len(M), c.margin, gd, ok))