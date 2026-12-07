import sys, math
sys.path.insert(0, ".")
from lattice_search import bd_det as B

lN, le = 1024.0, 1023.0

def dm_full(m, t_max=None):
    t_max = t_max if t_max is not None else m + 1
    def f(d):
        return max(B.margin(lN, le, d, m, k) for k in range(t_max + 1))
    lo, hi = 0.10, 0.45
    for _ in range(60):
        mid = (lo + hi) / 2
        if f(mid) > 0: lo = mid
        else: hi = mid
    return lo

print("full family delta_max at log2N=1024, t optimised, m -> 0..200")
for m in (10, 20, 40, 80, 120, 160, 200):
    v = dm_full(m, min(m + 1, 12))
    print(f"  m={m:4d} (t<=12) delta_max={v:.4f}")
print()
print("sublattice view: fix tau, t = round(tau*m), various m and log2N")
for tau in (0.0, 0.1, 0.2, 0.2152, 0.3, 0.5, 1.0):
    row = []
    for m in (100, 400, 1200):
        t = max(1, round(tau * m)) if tau else 0
        # delta_max scaled by log2N with e ~ N
        def f(d, m=m, t=t):
            return B.margin(1.0, 1.0, d / m, m, t)
        lo, hi = 0.0, 2.0
        if f(hi) > 0: row.append(hi); continue
        for _ in range(45):
            mid = (lo + hi) / 2
            if f(mid) > 0: lo = mid
            else: hi = mid
        row.append(lo)
    print(f"  tau={tau:6.4f} " + " ".join(f"{v:9.4f}" for v in row) + f"   closed={ (1+3*tau-3*tau*tau)/(2*(2+3*tau)):.4f}")
