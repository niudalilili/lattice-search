import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import family_bd, verify, instance as im, experiment, bound
from lattice_search.model import build_matrix
print('m delta dim margin recovered  (256-bit, no gcd)')
for m in (4,5,6):
    for delta in (0.16,):
        inst, sec = im.gen_rsa(bits=256, delta=delta, seed=1)
        sh = family_bd.gen_bd(inst.N, inst.e, m=m, t=0)
        M, monos = build_matrix(inst, sh)
        ld = experiment.manual_log2_abs_det(M, monos)
        c = bound.SuccessCondition(len(M), ld, inst.log2_e, m)
        r = verify.recover_factors(inst, M, monos, count=8)
        ok = r is not None and {r[0],r[1]}=={sec.p,sec.q}
        print('%d %.2f %3d %+8.2f %s' % (m, delta, len(M), c.margin, ok))