"""Pick a parameter triple with a healthy margin, using the closed form."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import bd_det


def main(bits=256):
    best = None
    for m in range(2, 13):
        for t in range(0, m + 1):
            for d in [0.14, 0.16, 0.18, 0.20, 0.22, 0.24]:
                mar = bd_det.margin(float(bits), float(bits), d, m, t)
                if mar > 80:
                    cand = (bd_det.dim(m, t), d, m, t, mar)
                    if best is None or cand[0] < best[0]:
                        best = cand
    print('smallest dim with margin > 80 bits:', best)
    if best:
        _, d, m, t, mar = best
        for mm, tt in [(m, t)]:
            print(f'chosen: m={mm} t={tt} delta={d} analytic_margin={mar:.1f}')


if __name__ == '__main__':
    main()