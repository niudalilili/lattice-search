"""A5 re-measurement after the lattice.log2_abs_det fix (temp files only)."""
import math, os, sys, tempfile, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lattice_search import experiment as ex, shift, model, lattice

P, Q = 4294967311, 4294967357
N, E = P * Q, P * Q - 12345
inst = model.Instance(N=N, e=E, delta=0.25, X=int(N ** 0.25), Y=2 * math.isqrt(N) + 1)
print("y0 = p+q =", P + Q, "| X bits", inst.X.bit_length(), "Y bits", inst.Y.bit_length())
print("%3s %3s %5s %11s %11s %9s %6s %5s %9s %9s" % (
    "m", "t", "dim", "log2_det", "exact(log2)", "margin", "ok", "G1", "g1_ms", "pipe_ms"))
obs = []
for m, t in ((1, 0), (2, 1), (3, 1), (4, 2), (5, 2), (6, 3)):
    t0 = time.perf_counter()
    shifts = shift.generate("bd_sublattice", N, E, m=m, t=t)
    M, monos = model.build_matrix(inst, shifts)
    err = None
    try:
        sc = model.score(inst, shifts)
        dim, l2d, margin, ok = sc.dim, sc.log2_det, sc.margin, sc.ok
    except Exception as exc:
        dim, l2d, margin, ok = len(M), None, None, None
        err = "%s: %s" % (type(exc).__name__, exc)
    pipe = time.perf_counter() - t0
    t0 = time.perf_counter()
    g1 = ex.gate1(M, monos, log2_det_claimed=l2d)
    g1_s = time.perf_counter() - t0
    print("%3d %3d %5d %11s %11.3f %9s %6s %5s %9.2f %9.2f" % (
        m, t, dim, "%.3f" % l2d if l2d is not None else "n/a",
        g1["manual_log2_det"], "%+.2f" % margin if margin is not None else "n/a",
        ok, g1["ok"], g1_s * 1e3, pipe * 1e3))
    if err:
        print("      pipeline error:", err)
    if g1["errors"]:
        print("      G1 errors:", g1["errors"])
    if margin is not None:
        obs.append((dim, margin))

g2 = ex.gate2([d for d, _ in obs], obs)
print("G2:", g2["status"], "|", g2["reason"])

p, q = 1000003, 1000033
N2, phi = p * q, (p - 1) * (q - 1)
e2 = pow(65537, -1, phi)
k = (e2 * 65537 - 1) // phi
g3 = ex.gate3_root((k, p + q), expected=(k, p + q),
                   u_of=lambda v: (e2 * 65537 - 1) // (N2 + 1 - v))
print("G3 (y0 = p+q):", g3["ok"], g3["root"], "identity:", g3["identity_ok"])

with tempfile.TemporaryDirectory() as td:
    path = os.path.join(td, "experiments.jsonl")
    for i, (dim, mg) in enumerate(obs):
        ex.append(path, ex.make_record(
            id="A5-%d" % i, family="bd_sublattice", N_bits=N.bit_length(),
            e_bits=E.bit_length(), dim=dim, log2_det=0.0, backend="flint",
            margin_bits=mg, params={"m": i + 1}, g1_manual_det=True,
            g2_dim_sweep=[d for d, _ in obs] if g2["ok"] else None,
            g3_root=None, notes="A5 re-bench"))
    rows = ex.load(path)
    print("temp records:", len(rows), "all valid:", all(not ex.validate(r) for r in rows))
