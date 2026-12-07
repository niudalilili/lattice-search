
"""Environment self-check for lattice-search.

Exit code 0 = ready for E1-E8. Exit code 1 = something critical is missing.
Run: python scripts/check_env.py
"""
import platform
import random
import sys
import time

OK, WARN, BAD = "[OK]", "[WARN]", "[FAIL]"
failures = []


def line(tag, msg):
    print(f"{tag} {msg}")


def check_modules():
    mods = [("flint", "python-flint"), ("sympy", "sympy"),
            ("gmpy2", "gmpy2"), ("numpy", "numpy")]
    for mod, pkg in mods:
        try:
            m = __import__(mod)
            ver = getattr(m, "__version__", None)
            if not isinstance(ver, str):
                v = getattr(m, "version", None)
                ver = v() if callable(v) else (v if isinstance(v, str) else "?")
            if not isinstance(ver, str):
                ver = "?"
            line(OK, f"{pkg:14s} {ver}")
        except Exception as exc:
            line(BAD if mod == "flint" else WARN, f"{pkg:14s} missing ({exc})")
            if mod == "flint":
                failures.append(pkg)


def check_backends():
    sys.path.insert(0, ".")
    from lattice_search import backends
    names = backends.available_backends()
    line(OK if "flint" in names else WARN, f"backends: {names}")
    return "flint" in names


def bench_lll(dim=80, bits=300):
    random.seed(0)
    from lattice_search import backends
    M = [[random.getrandbits(bits) for _ in range(dim)] for _ in range(dim)]
    t = time.time()
    backends.reduce_basis(M)
    return time.time() - t


def bench_resultant(deg=8, bits=2000):
    random.seed(0)
    from flint import fmpz_poly
    a = [random.getrandbits(bits) for _ in range(deg + 1)]
    b = [random.getrandbits(bits) for _ in range(deg + 1)]
    t = time.time()
    fmpz_poly(a).resultant(fmpz_poly(b))
    return time.time() - t


def main():
    print("=" * 62)
    print("lattice-search environment check")
    print("=" * 62)
    line(OK, f"python {sys.version.split()[0]} on {platform.platform()}")
    line(OK, f"machine: {platform.machine()}")
    print("-" * 62)
    check_modules()
    print("-" * 62)
    has_flint = check_backends()
    if has_flint:
        try:
            line(OK, f"LLL dim=80/300bit     {bench_lll():.3f}s")
            line(OK, f"resultant deg=8/2000b {bench_resultant():.3f}s")
        except Exception as exc:
            line(BAD, f"benchmark failed: {exc}")
            failures.append("benchmark")
    print("-" * 62)
    if failures:
        line(BAD, f"NOT READY: {failures}")
        return 1
    line(OK, "READY for E1-E8 (dim <= 200)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
