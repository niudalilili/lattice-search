"""Asymptotic study of the canonical BD family with the closed-form determinant."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import bd_det


def best_delta(bits, m, t_max=None):
    log2N = float(bits)
    t_max = t_max if t_max is not None else m
    def best(d):
        return max(bd_det.margin(log2N, log2N, d, m, t) for t in range(0, t_max + 1))
    lo, hi = 0.05, 0.49
    if best(hi) > 0:
        return hi
    for _ in range(50):
        mid = (lo + hi) / 2
        if best(mid) > 0:
            lo = mid
        else:
            hi = mid
    return lo


if __name__ == '__main__':
    for bits in (256, 1024, 4096):
        print(f'--- bits={bits}')
        for m in range(2, 15, 2):
            d = best_delta(bits, m)
            print(f'  m={m:2d} delta_max={d:.4f}')