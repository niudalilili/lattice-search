"""Numeric verification of the two asymptotic readings of bd_det's family.

(a) LEAD'S READING: restrict the y-block to the sub-lattice t = tau*m
    (i.e. j = 1..tau*m) and let m -> infinity. The margin is then exactly
    linear in delta, so delta_max(tau) = delta_bd + (slope)*(1/2)*log2N
    and we can read off the formula numerically with arbitrary precision.
(b) FULL-FAMILY READING: keep all y-shifts (j = 1..m) for each m; here
    y is effectively unbounded, so delta_max grows like log2N with m and the
    limit is not a delta bound at all -- the family is not the "t = tau*m"
    family, it is the m -> inf family.
"""
import sys

sys.path.insert(0, ".")

from lattice_search import bd_det as B  # noqa: E402


def delta_max_scaled(m, t, lN=1.0, le=1.0, lo=0.0, hi=5.0, iters=60):
    """delta_max when log2N = log2e = 1; rescale to log2N = n by *n."""
    if B.margin(lN, le, hi, m, t) > 0:
        return hi
    if B.margin(lN, le, lo, m, t) <= 0:
        return lo
    for _ in range(iters):
        mid = (lo + hi) / 2
        if B.margin(lN, le, mid, m, t) > 0:
            lo = mid
        else:
            hi = mid
    return lo


def closed(t):
    return (1 + 3 * t - 3 * t * t) / (2 * (2 + 3 * t))


def main():
    print("(a) sub-lattice family t = tau*m, m -> inf (delta scaled to log2N = 1)")
    print(" tau    m=2000     m=8000     m=32000    closed form   diff(m=32000)")
    for tau in (0.0, 0.1, 0.2, 0.2152, 0.3, 0.5, 0.75, 1.0):
        vals = []
        for m in (2000, 8000, 32000):
            vals.append(delta_max_scaled(m, max(1, round(tau * m))))
        c = closed(tau)
        print(f"{tau:5.4f} " + " ".join(f"{v:10.6f}" for v in vals) +
              f" {c:12.6f} {vals[-1] - c:+.2e}")
    best_tau = max((t / 1000.0 for t in range(0, 1001)), key=closed)
    print(f"closed form: max {closed(best_tau):.6f} at tau = {best_tau:.4f}")
    print()
    print("(b) full family (all y-shifts j = 1..m), delta_max scaled by log2N")
    print("  m     t=m      delta_max/log2N")
    for m in (2, 4, 8, 16, 32, 64):
        v = delta_max_scaled(m, m)
        print(f"{m:4d} {m:6d}    {v:.4f}")


if __name__ == "__main__":
    main()
