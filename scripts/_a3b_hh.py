import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import shift, verify, instance as im
from lattice_search.model import build_matrix
from lattice_search import experiment, bound
import math
inst, sec = im.gen_rsa(bits=256, delta=0.25, seed=1)
N, e, k = inst.N, inst.e, sec.k
y0 = sec.p + sec.q
for m,t in [(2,1),(3,1)]:
    sh = shift.generate('bd_sublattice', N, e, m=m, t=t)
    M, monos = build_matrix(inst, sh)
    ld = experiment.manual_log2_abs_det(M, monos)
    cond = bound.SuccessCondition(len(M), ld, inst.log2_e, m)
    print('m=%d dim=%d log2det=%.2f margin=%+.2f' % (m, len(M), ld, cond.margin))
    vs = verify.short_vectors(M, count=8)
    for idx, v in enumerate(vs[:3]):
        h = verify.poly_from_vector(v, monos, inst.X, inst.Y)
        nv = sum(c*c for c in v)
        import math
        log2norm = 0.5*math.log2(nv) if nv else float('-inf')
        val = verify.poly_eval(h, k, y0)
        print('   vec%d log2||v||=%.1f  h(k,y0)=%s  ==0? %s' % (idx, log2norm, 'HUGE' if abs(val)>10**20 else val, val==0))
    print('   HH needs ||v|| < e^m/sqrt(dim) = 2^(%.1f)' % (m*math.log2(e) - 0.5*math.log2(len(M))))