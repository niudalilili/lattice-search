import sys
sys.path.insert(0, ".")
from lattice_search import bd_det as B

lN, le = 1024.0, 1023.0

def dm_single(m, t, lo=0.10, hi=0.45, iters=60):
    f = lambda d: B.margin(lN, le, d, m, t)
    if f(hi) > 0:
        return hi
    if f(lo) <= 0:
        return lo
    for _ in range(iters):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return lo

print("fixed-(m,t) canonical family at 1024-bit: which (m,t) pass 0.26?")
best = []
for m in range(1, 21):
    for t in range(0, m + 2):
        v = dm_single(m, t)
        best.append((v, m, t, B.dim(m, t)))
best.sort(reverse=True)
for v, m, t, d in best[:12]:
    print(f"  m={m:3d} t={t:3d} dim={d:5d}  delta_max={v:.4f}")
print()
print("t=0 (x-only / BD original) vs t>0:")
for m in (4, 10, 16, 20):
    print(f"  m={m:3d}  t=0 -> {dm_single(m, 0):.4f}   t=1 -> {dm_single(m, 1):.4f}   t=2 -> {dm_single(m, 2):.4f}")
