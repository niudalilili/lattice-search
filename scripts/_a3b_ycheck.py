import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import instance as im
bad=0; tot=0; tight=1.0
for bits in (128,256,512,1024):
    for seed in range(6):
        inst, sec = im.gen_rsa(bits=bits, delta=0.25, seed=seed)
        tot+=1
        y0=sec.p+sec.q
        ok = (y0 < inst.Y) and (sec.k <= inst.X)
        if not ok: bad+=1; print('FAIL', bits, seed)
        if inst.Y: tight=min(tight, (inst.Y-y0)/inst.Y)
print('ok: %d/%d; tightest slack %.3f%%' % (tot-bad, tot, tight*100))