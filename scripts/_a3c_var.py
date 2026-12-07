import sys, math
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import bd_det, instance as im, family_bd, experiment
from lattice_search.model import build_matrix
inst, sec = im.gen_rsa(bits=256, delta=0.25, seed=1)
lN, le = inst.log2_N, inst.log2_e
variants = {'bd': family_bd.gen_bd, 'briefed': family_bd.gen_bd_briefed, 'plain': family_bd.gen_bd_plain}
print('variant  m t dim  analytic  numeric   diff')
for name, fn in variants.items():
    for m,t in [(2,1),(3,1)]:
        a = bd_det.margin(lN, le, 0.25, m, t)
        sh = fn(inst.N, inst.e, m, t)
        M, monos = build_matrix(inst, sh)
        ld = experiment.manual_log2_abs_det(M, monos)
        w = len(M)
        n = (m*le - 0.5*math.log2(w)) - (ld/w + (w-1)/4.0)
        print('%-8s %d %d %3d  %+8.2f  %+8.2f  %+7.2f' % (name,m,t,w,a,n,a-n))