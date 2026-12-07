import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import family_bd, verify, instance as im, experiment, bound
from lattice_search.model import build_matrix
print('512-bit m=4..8: find max delta with recovered=True (bisect)')
for m in (3,4,5,6):
    lo, hi = 0.15, 0.26
    best=None
    for _ in range(7):
        mid=(lo+hi)/2
        inst, sec = im.gen_rsa(bits=512, delta=mid, seed=1)
        sh = family_bd.gen_bd(inst.N, inst.e, m=m, t=0)
        M, monos = build_matrix(inst, sh)
        r = verify.recover_factors(inst, M, monos, count=8)
        ok = r is not None and {r[0],r[1]}=={sec.p,sec.q}
        if ok: best=mid; lo=mid
        else: hi=mid
    print('  m=%d max delta recovered ~ %.4f' % (m, best if best else 0))