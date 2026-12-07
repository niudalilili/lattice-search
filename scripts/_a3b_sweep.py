import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
sys.path.insert(0, r'D:\Objet\2026\ai\rsa\repro')
from repro import e2_bd
print('m  t  dim  margin_bits  reduce_s  recovered  polys_zero_at_root')
for m in range(2,7):
    for t in (1,2):
        r = e2_bd.run_one('bd_sublattice', bits=512, delta=0.25, m=m, t=t, seed=11)
        print('%d  %d  %3d  %10s  %8s  %s' % (m, t, r['dim'], r['margin'], r['reduce_seconds'], r['recovered']))