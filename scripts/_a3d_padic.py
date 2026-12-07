import sys, math
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
import sympy as sp
from lattice_search import family_bd, verify, instance as im
from lattice_search.model import build_matrix, Shift

inst, sec = im.gen_rsa(bits=256, delta=0.14, seed=1)
N, e, k, y0 = inst.N, inst.e, sec.k, sec.p + sec.q
sh = family_bd.gen_bd(N, e, m=3, t=0)
print('X =', inst.X, ' power2?', inst.X & (inst.X-1)==0)
print('Y =', inst.Y, ' power2?', inst.Y & (inst.Y-1)==0)
print()
def analyse(X, Y, label):
    inst2 = im.Instance(N=N, e=e, delta=inst.delta, X=X, Y=Y)
    M, monos = build_matrix(inst2, sh)
    polys, d = verify._short_polys(inst2, M, monos, count=10)
    vanishes = sum(1 for h in polys if verify.check_integer_root(h, k, y0))
    x,y = sp.symbols('x y')
    gdeg = None
    if len(polys) >= 2:
        g = verify._gcd_bivariate(polys[0], polys[1])
        gdeg = g.total_degree() if g is not None else 0
    r = verify.recover_factors(inst2, M, monos, count=8)
    print('%-18s npolys=%d vanish=%d  gcd(h0,h1)=%s  recovered=%s' % (label, len(polys), vanishes, gdeg, r is not None))
    return polys
pA = analyse(inst.X, inst.Y, 'X,Y (default)')
pB = analyse(inst.X+1, inst.Y+1, 'X+1,Y+1')
pC = analyse(inst.X+1, inst.Y, 'X+1,Y')
pD = analyse(inst.X, inst.Y+1, 'X,Y+1')