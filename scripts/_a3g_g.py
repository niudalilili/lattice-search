import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import sympy as sp
from lattice_search import family_bd, verify, instance as im
from lattice_search.model import build_matrix
X,Y=sp.symbols('x y')
inst, sec = im.gen_rsa(bits=512, delta=0.24, seed=1)
k,y0=sec.k,sec.p+sec.q
for m,t in [(5,1),(3,1),(4,1)]:
    sh=family_bd.gen_bd(inst.N,inst.e,m=m,t=t)
    M,monos=build_matrix(inst,sh)
    polys,_=verify._short_polys(inst,M,monos,count=8)
    van=[i for i in range(len(polys)) if verify.check_integer_root(polys[i],k,y0)]
    hs=[sp.Poly(verify._to_sympy_expr(h,X,Y),X,Y) for h in polys]
    g=hs[van[0]]
    for i in van[1:]: g=sp.gcd(g,hs[i])
    d=g.total_degree()
    print('m=%d t=%d dim=%d van=%d/%d  subsetgcd_deg=%d  even=%s' % (m,t,len(M),len(van),len(polys),d,d%2==0))
    if d%2!=0: print('   -> ODD degree: c*L^p assumption fails')