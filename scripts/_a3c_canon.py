import sys, math
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import bd_det, family_bd, instance as im, verify
from lattice_search.model import build_matrix
inst, sec = im.gen_rsa(bits=512, delta=0.28, seed=3)
lN, le = inst.log2_N, inst.log2_e
k, y0 = sec.k, sec.p+sec.q
print('512-bit delta=0.28: briefed (canonical) family')
print('m t dim analytic margin  short_vec_norm_bits  polys_zero_at_root  recovered')
for m,t in [(2,2),(3,2),(4,2),(4,3)]:
    a = bd_det.margin(lN, le, 0.28, m, t)
    sh = family_bd.gen_bd_briefed(inst.N, inst.e, m, t)
    M, monos = build_matrix(inst, sh)
    vs = verify.short_vectors(M, count=8)
    nb = 0.5*math.log2(sum(c*c for c in vs[0])) if vs else -1
    polys,_ = verify._short_polys(inst, M, monos, count=8)
    z = sum(verify.check_integer_root(h,k,y0) for h in polys)
    rec = verify.recover_factors(inst, M, monos, count=8)
    print('%d %d %3d  %+8.2f  %.1f  %d/%d  %s' % (m,t,bd_det.dim(m,t),a,nb,z,len(polys),rec is not None))