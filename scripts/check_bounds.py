"""Sanity check: does the instance generator's X, Y really bound the root (k, p+q)?"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search.instance import gen_rsa  # noqa: E402


def main():
    bad = 0
    worst = 1.0
    total = 0
    for bits in (128, 256, 512, 1024):
        for seed in range(6):
            inst, sec = gen_rsa(bits, 0.25, seed=seed)
            total += 1
            slack = (inst.Y - sec.y0) / inst.Y
            if sec.y0 >= inst.Y or sec.k > inst.X:
                bad += 1
                print(f'FAIL bits={bits} seed={seed} y0={sec.y0} Y={inst.Y}')
            worst = min(worst, slack)
    print(f'checked={total} violations={bad} worst_relative_slack={worst:.4f}')
    return 0 if bad == 0 else 1


if __name__ == '__main__':
    raise SystemExit(main())