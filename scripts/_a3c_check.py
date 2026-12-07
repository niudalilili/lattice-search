import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import bd_det, instance as im, shift
from lattice_search.model import build_matrix, score
from lattice_search import experiment, bound
import math
print('m t dim  analytic  numeric  diff')
for bits in (256,):
    inst, sec = im.gen_rsa(bits=bits, delta=0.25, seed=1)
    lN, le = inst.log2_N, inst.log2_e
    for m in (2,3,4):
        for t in (1,2):
            a = bd_det.margin(lN, le, 0.25, m, t)
            sh = shift.generate('bd_sublattice', inst.N, inst.e, m=m, t=t)
            M, monos = build_matrix(inst, sh)
            ld = experiment.manual_log2_abs_det(M, monos)
            w = len(M)
            n = (m*le - 0.5*math.log2(w)) - (ld/w + (w-1)/4.0)
            print('%d %d %3d  %+8.2f  %+8.2f  %+7.2f  dim_analytic=%d dim_real=%d' % (m,t,w,a,n,a-n,bd_det.dim(m,t),w))