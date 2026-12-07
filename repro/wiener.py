"""Wiener attack: recover d when d < N^(1/4) (continued fractions).

Pure standard library. Usage:
    python repro/wiener.py            # self-test with a 1024-bit instance
"""
import random
import sys
from math import gcd, isqrt


def convergents(num, den):
    """Yield (k, d) convergents of num/den."""
    a = []
    while den:
        q, r = divmod(num, den)
        a.append(q)
        num, den = den, r
    p_prev, p_cur = 1, a[0]
    q_prev, q_cur = 0, 1
    yield p_cur, q_cur
    for ai in a[1:]:
        p_prev, p_cur = p_cur, ai * p_cur + p_prev
        q_prev, q_cur = q_cur, ai * q_cur + q_prev
        yield p_cur, q_cur


def wiener_attack(e, n):
    """Return d if recoverable, else None."""
    for k, d in convergents(e, n):
        if k == 0:
            continue
        phi = (e * d - 1) // k
        s = n - phi + 1              # p + q
        disc = s * s - 4 * n
        if disc < 0:
            continue
        root = isqrt(disc)
        if root * root != disc:
            continue
        p = (s + root) // 2
        if p > 1 and n % p == 0:
            return d
    return None


def _is_probable_prime(n, rounds=32):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for _ in range(rounds):
        a = random.randrange(2, n - 1)
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def gen_prime(bits, rng=random.SystemRandom()):
    while True:
        cand = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if _is_probable_prime(cand):
            return cand


def main():
    bits = 1024
    p = gen_prime(bits // 2)
    q = gen_prime(bits // 2)
    n = p * q
    phi = (p - 1) * (q - 1)
    d = gen_prime(200)                    # ~200 bits < N^0.25 (=256 bits)
    while gcd(d, phi) != 1:
        d = gen_prime(200)
    e = pow(d, -1, phi)
    rec = wiener_attack(e, n)
    ok = rec == d
    print(f'n={n.bit_length()} bits, d={d.bit_length()} bits, recovered={rec == d}')
    if ok:
        print('factor check:', (p - 1) * (q - 1) == (e * rec - 1) // ((e * rec - 1) // phi))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())