"""Throw-away harness for A4: delta_max / dimension_sweep on the analytic
Boneh-Durfee small-inverse model (no lattice; see the CUSTOMER NOTE at the end).

Why not the real lattice: the shared layer cannot score a real instance today.
  * instance.gen_rsa builds X ~ N^delta, which bounds k by N^delta. BD needs
    k < e (1023 bits on a 1024-bit N), so every margin computed from it is
    <= 0 by construction.
  * model.build_matrix emits one row per shift; the rectangle shift list
    repeats a monomial, so rows > columns and lattice.log2_abs_det raises
    IndexError on ANY real instance.
  * with m = max e_power, margin > 0 reduces to "average determinant exponent
    < log2 e", in which no root bound appears; the 0.292 story is invisible.

The model used here (Boneh-Durfee 1999, Theorem 2 / Herrmann-May PKC 2010):
    delta_max(beta) = 1 - 1/sqrt(2) + 1/sqrt(2)*(1 - sqrt(beta)) - (1 - beta)/4
    beta = log2(e)/log2(N)
It satisfies beta=1 -> 1 - 1/sqrt(2) = 0.29289 (BD), beta=0.5 -> 0.25 (Wiener),
beta=0.25 -> 0.125 (trivial small inverse limit). delta_max is the delta at
which the margin crosses zero, so bisection must return it to 1e-12.
"""
import math
import sys
import time

sys.path.insert(0, ".")

from lattice_search import optimize as O  # noqa: E402

HALF = 1.0 / math.sqrt(2.0)


def bd_delta_max(beta=1.0):
    return 1.0 - HALF + HALF * (1.0 - math.sqrt(beta)) - (1.0 - beta) / 4.0


def margin_bd(delta, beta=1.0):
    return delta - bd_delta_max(beta)


def main():
    print("== delta_max on the analytic BD small-inverse threshold ==")
    print(" beta   delta_max   closed form       err   evals    t(s)")
    for beta in (1.0, 0.95, 0.9, 0.8, 0.7, 0.6, 0.5, 0.25):
        calls = []

        def fn(delta, beta=beta, calls=calls):
            calls.append(delta)
            return margin_bd(delta, beta)

        t0 = time.perf_counter()
        got = O.delta_max(fn, lo=0.15, hi=0.5, tol=1e-12)
        dt = time.perf_counter() - t0
        ref = bd_delta_max(beta)
        print(f"{beta:6.2f} {got:11.9f} {ref:12.9f} {abs(got - ref):9.1e} {len(calls):6d} {dt:8.5f}")

    print()
    print("== stability: same curve, different windows / tolerances (beta=1) ==")
    for (lo, hi, tol) in ((0.15, 0.5, 1e-4), (0.2, 0.4, 1e-6),
                          (0.25, 0.35, 1e-9), (0.0, 0.5, 1e-12), (0.28, 0.30, 1e-12)):
        got = O.delta_max(lambda d: margin_bd(d, 1.0), lo=lo, hi=hi, tol=tol)
        print(f"  lo={lo!s:<5} hi={hi!s:<5} tol={tol!s:<8} -> {got:.12f}  (err {abs(got - 0.2928932188134524):.1e})")

    print()
    print("== dimension_sweep on the finite-dim form (bias added to the margin) ==")

    def family(inst, params):
        return params["dim"]

    cases = (
        ("bias = 0.5/dim       ", lambda dim: 0.5 / dim),
        ("bias = 2/sqrt(dim)   ", lambda dim: 2.0 / math.sqrt(dim)),
        ("bias = 0 (flat)      ", lambda dim: 0.0),
        ("bias = 0.0004*dim    ", lambda dim: 0.0004 * dim),
        ("bias = 0.2*log(dim)  ", lambda dim: 0.2 * math.log(dim)),
    )
    for label, bias in cases:
        def params_of(dim, bias=bias):
            return {'dim': dim, 'margin': margin_bd(0.26) + bias(dim)}
        t0 = time.perf_counter()
        try:
            sweep = O.dimension_sweep(family, None, [20, 40, 80, 160], params_of)
            ps = [round(v, 4) for _, v in sweep]
            print(f'  {label} PASS/{O.dimension_sweep.last_evidence["reason"]:<8} {ps}  {time.perf_counter()-t0:.4f}s')
        except O.DivergenceError as exc:
            ev = exc.evidence
            ps = [None if v is None else round(v, 4) for _, v in exc.sweep]
            print(f'  {label} REJECT/{ev.get("reason"):<8} {ps}  {time.perf_counter()-t0:.4f}s')
            print(f'        {ev.get("detail", "")[:150]}')

    print()
    print("== coordinate_descent / grid_search on the theta space (m, t) ==")
    def theta(m, t):
        # synthetic margin surface: optimum at (m, t) = (12, 4)
        return 100.0 - (m - 12) ** 2 * 0.5 - (t - 4) ** 2 * 2.0
    t0 = time.perf_counter()
    res = O.coordinate_descent({"m": 2, "t": 0}, {"m": (1, 40), "t": (0, 10)}, theta)
    dt = time.perf_counter() - t0
    print(f"  started (2,0) value {res['start_value']:.1f} -> best {res['best']} "
          f"value {res['best_value']:.1f}  moves={len(res['moves'])} sweeps={res['sweeps']} "
          f"evaluations={res['evaluations']} {dt*1000:.2f} ms")
    t0 = time.perf_counter()
    best, all_ = O.grid_search({"m": range(1, 31), "t": range(0, 9)},
                               lambda m, t: theta(m, t))
    dt = time.perf_counter() - t0
    print(f"  grid 30x9 = {len(all_)} points -> best {best[0][0]} value {best[0][1]:.1f} "
          f"{dt*1000:.2f} ms")

    print()
    print("== note: tests/test_optimize.py drives the same searches with the synthetic")
    print("   scored with the synthetic model 0.292 - delta + 1e-3*log m; see the report.")
    print()
    print("NOTE: analytic threshold model only -- no LLL, no algebraic independence")
    print("      (R4), no G3 root. It certifies the solver, it does not attack an RSA key.")


if __name__ == "__main__":
    main()