import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import bd_det
lN = 1024.0; le = 1024.0
print('large-m delta_max (canonical family):')
for m in (40, 60, 80, 120, 200):
    print('  m=%-4d delta_max=%.5f  (dim=%d)' % (m, bd_det.delta_max(lN, le, m, t_max=m//4+2), bd_det.dim(m, m//4+2)))
print()
print('best margin at delta=0.269..0.275 over wide m,t:')
for delta in (0.269, 0.272, 0.275, 0.28, 0.285):
    best=(-1e9,0,0,0)
    for m in range(1,40):
        for t in range(0, m//2+3):
            mg = bd_det.margin(lN, le, delta, m, t)
            if mg > best[0]: best=(mg,m,t,bd_det.dim(m,t))
    print('  delta=%.3f  best %+8.2f  m=%d t=%d dim=%d' % (delta, *best))