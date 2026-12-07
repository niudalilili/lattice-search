import sys
sys.path.insert(0, ".")
from lattice_search import bd_det as B

lN, le = 1024.0, 1023.0

def dm_full(m, t_max, lo=0.10, hi=0.45, iters=60):
    f = lambda d: max(B.margin(lN, le, d, m, k) for k in range(t_max + 1))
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

print("lead reproduction: delta_max at 1024-bit, t optimised over 0..m+1")
print("   m    t*   dim    delta_max")
for m in (2, 4, 6, 8, 10, 12, 14):
    v = dm_full(m, m + 1)
    t_star = max(range(m + 2), key=lambda k: B.margin(lN, le, v - 1e-9, m, k))
    print(f"{m:4d} {t_star:5d} {B.dim(m, t_star):6d}   {v:.4f}")
print("(lead measured 0.247, 0.259, 0.265, 0.267 for m = 2, 6, 10, 14)")
print()
print("Full-family limit: grow t together with m so t* is interior")
print("   m    t_max   t*    dim     delta_max")
for m in (20, 40, 80, 160, 320):
    tm = max(4, round(0.25 * m))
    v = dm_full(m, tm)
    t_star = max(range(tm + 1), key=lambda k: B.margin(lN, le, v - 1e-9, m, k))
    print(f"{m:4d} {tm:6d} {t_star:5d} {B.dim(m, t_star):7d}   {v:.4f}   (t* interior: {t_star < tm})")
