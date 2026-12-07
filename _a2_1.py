import sys, time
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import bd_det as BD
t0=time.time()
for bits in (1024, 4096):
    lN, le = float(bits), float(bits)
    row=[]
    for m in (2,4,6,8,10,14,20):
        d = BD.delta_max(lN, le, m)
        row.append(f'm={m}:{d:.4f}')
    print(bits, ' '.join(row))
print('time', round(time.time()-t0,2))
print()
print('margin at delta=0.29, 1024 bits (canonical family):')
for m in (2,4,6,8,10):
    best = max((BD.margin(1024,1024,0.29,m,t), t) for t in range(0,m+1))
    print(f'  m={m} dim={BD.dim(m,best[1])} t={best[1]} margin={best[0]:.1f}')
