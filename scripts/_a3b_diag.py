import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import shift, verify, instance as im
from lattice_search.model import build_matrix
inst, sec = im.gen_rsa(bits=256, delta=0.25, seed=1)
N, e, k = inst.N, inst.e, sec.k
y0 = sec.p + sec.q
print('k<X', k<inst.X, 'p+q<Y', y0<inst.Y, ' X bits', inst.X.bit_length(), 'Y bits', inst.Y.bit_length())
for m,t in [(2,1),(3,1),(4,1)]:
    sh = shift.generate('bd_sublattice', N, e, m=m, t=t)
    M, monos = build_matrix(inst, sh)
    polys, diag = verify._short_polys(inst, M, monos, count=8)
    ok = sum(verify.check_integer_root(h,k,y0) for h in polys)
    # do shifts vanish MOD e at root?
    modok = sum(1 for s in sh if verify.poly_eval(s.poly,k,y0) % e == 0)
    print('m=%d t=%d dim=%d: polys=%d skipped=%d  zero_at_root=%d  shifts==0 mod e: %d/%d'
          % (m,t,len(M),len(polys),diag['skipped'],ok,modok,len(sh)))