"""Numeric verification of the two asymptotic readings of bd_det's family."""
import sys, time

sys.path.insert(0, ".")

from lattice_search import bd_det as B  # noqa: E402


def tpos(m, tau):
    return max(1, round(tau * m))


def delta_max_scaled(m, t, lN=1.0, le=1.0, lo=0.0, hi=3.0, iters=45):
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
    ms = [int(x) for x in sys.argv[1:]] or [200, 800]
    print("(a) sub-lattice t = tau*m, delta_max scaled by log2N")
    print(" tau   " + " ".join(f"{m:>10d}" for m in ms) + "   closed    diff")
    for tau in (0.0, 0.1, 0.2, 0.2152, 0.3, 0.5, 0.75, 1.0):
        t0 = time.perf_counter()
        vals = [delta_max_scaled(m, tpos(m, tau)) for m in ms]
        c = closed(tau)
        print(f"{tau:5.4f} " + " ".join(f"{v:10.6f}" for v in vals) +
              f" {c:9.6f} {vals[-1] - c:+.2e}  ({time.perf_counter()-t0:.1f}s)")
    best = max((k / 1000.0 for k in range(1001)), key=closed)
    print(f"closed form max {closed(best):.6f} at tau {best:.4f}")


if __name__ == "__main__":
    main()
