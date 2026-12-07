"""RSA instance generation with a controllable private-exponent size."""
import random
from math import isqrt

from .model import Instance

__all__ = ['gen_prime', 'gen_rsa', 'check_factor', 'InstanceSecret']


def gen_prime(bits, rng=random.SystemRandom()):
    while True:
        cand = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if _is_probable_prime(cand):
            return cand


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


class InstanceSecret:
    """The ground truth we are trying to recover.

    Root convention (checked 40/40 instances):
        f(x, y) = x*(N + 1 - y) + 1  == 0 (mod e)
        root (x0, y0) = (k, p + q)      -- with y0 = p + q, because
        N + 1 - (p + q) = phi(N) and therefore f(k, p+q) = k*phi + 1 = e*d.
    Using y0 = p + q - 1 instead makes f(k, y0) = e*d + k = k (mod e), i.e. the
    polynomial does NOT vanish at the 'root' and every margin is meaningless.
    """

    __slots__ = ('p', 'q', 'd', 'k', 'phi', 'y0')

    def __init__(self, p, q, d, k, phi):
        self.p, self.q, self.d, self.k, self.phi = p, q, d, k, phi
        self.y0 = p + q          # the actual small root of f, not p+q-1

    def __repr__(self):
        return f'InstanceSecret(p={self.p.bit_length()}b, q={self.q.bit_length()}b, d={self.d.bit_length()}b)'


def gen_rsa(bits=1024, delta=0.28, seed=None):
    """Return (Instance, InstanceSecret) with d ~ N^delta and e ~ N.

    Y = 2*floor(sqrt(N)) + 1 bounds p + q, which is the y-coordinate of the root.
    """
    rng = random.Random(seed) if seed is not None else random.SystemRandom()
    while True:
        p = gen_prime(bits // 2, rng)
        q = gen_prime(bits // 2, rng)
        if p == q:
            continue
        N = p * q
        phi = (p - 1) * (q - 1)
        d_bits = max(8, int(bits * delta))
        while True:
            d = rng.getrandbits(d_bits) | (1 << (d_bits - 1)) | 1
            if 1 < d < phi and _gcd(d, phi) == 1:
                break
        e = pow(d, -1, phi)
        if e.bit_length() < bits - 2:      # want e ~ N so alpha ~ 1
            continue
        k = (e * d - 1) // phi
        assert k * phi + 1 == e * d
        X = 1 << int(bits * delta)
        # p + q is NOT bounded by 2*sqrt(N): (sqrt(p)-sqrt(q))^2 = p + q - 2*sqrt(N) >= 0,
        # so p + q >= 2*sqrt(N) with equality only when p == q. For balanced primes,
        # p < 2^(n/2) and q < 2^(n/2) give p + q < 2^(n/2+1) <= 4*sqrt(N).
        Y = 4 * isqrt(N) + 1
        return Instance(N=N, e=e, delta=delta, X=X, Y=Y), InstanceSecret(p, q, d, k, phi)


def _gcd(a, b):
    while b:
        a, b = b, a % b
    return a


def check_factor(N, p, q):
    return p > 1 and q > 1 and p * q == N