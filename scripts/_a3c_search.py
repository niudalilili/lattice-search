import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import bd_det
lN = 1024.0; le = 1024.0
print('bits=1024, log2N=log2e=1024 -- search m,t for margin>0 at given delta')
for delta in (0.27, 0.28, 0.285):
    best = None
    for m in range(1, 15):
        for t in range(0, m+2):
            mg = bd_det.margin(lN, le, delta, m, t)
            if best is None or mg > best[0]:
                best = (mg, m, t, bd_det.dim(m,t))
    print('delta=%.3f  best margin %+8.2f at m=%d t=%d dim=%d' % (delta, *best))
print()
print('delta_max for each m (canonical family):')
for m in (2,4,6,8,10,14,20,30):
    print('  m=%-3d delta_max=%.4f' % (m, bd_det.delta_max(lN, le, m)))