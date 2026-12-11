"""DEPRECATED historical E8-b runner.

New information-delta release experiments must use:
    python scripts/run_v4.py --suite info
which writes schema-v2 records under notes/release/v4/.
This file is retained only to reproduce the old e8_b.jsonl history.

E8-b runner: one grid point per child process, hard cap, incremental jsonl.

`python scripts/e8_run.py --scenario A --dy 0 8 16 32 --delta 0.24 0.25 0.26 ...`

Design notes (all measured, not assumed):
  * a cell whose HH margin is negative can wedge verify.recover_factors for
    minutes (resultant of high-degree bivariate polys). Each point therefore
    runs in its own process and is killed at --budget (default 45 s);
  * shrinking Y below log2(p+q) puts the real root outside the box -- such a
    point is physically unwinnable and is recorded as root_inside=false, NOT
    as an attack failure;
  * everything is appended to notes/e8_b.jsonl (one line per point).
"""
import json, os, subprocess, sys, time
from math import log2

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _ROOT)


def analytic(log2N, log2e, delta, dx=0.0, dy=0.0, m=4, t=1):
    from lattice_search import bd_det
    sy = (sum(b for _k, _i, _a, b in bd_det.x_pivots(m))
          + sum(b for _k, _j, _a, b in bd_det.y_pivots(m, t)))
    w = bd_det.dim(m, t)
    return bd_det.margin(log2N - dx, log2e, delta, m, t) + sy * dy / w


def _one(dx, dy, delta, bits, m, t, seed):
    """Child process body."""
    from lattice_search import instance as I, shift as S, verify
    from lattice_search.model import Instance, build_matrix
    inst, sec = I.gen_rsa(bits=bits, delta=delta, seed=seed)
    X = inst.X >> dx if dx else inst.X
    Y = inst.Y >> dy if dy else inst.Y
    inside = sec.k < X and sec.y0 < Y
    t0 = time.time()
    sh = S.generate("bd_sublattice", inst.N, inst.e, m=m, t=t)
    box = Instance(inst.N, inst.e, delta, X, Y)
    rows, monos = build_matrix(box, sh)
    found = verify.recover_factors(box, rows, monos, count=8)
    return {"dx": dx, "dy": dy, "delta": round(delta, 4), "bits": bits,
            "m": m, "t": t, "seed": seed,
            "x_bits": log2(inst.X) - dx, "y_bits": log2(inst.Y) - dy,
            "root_inside": bool(inside),
            "analytic": round(analytic(log2(inst.N), log2(inst.e), delta, dx, dy, m, t), 3),
            "recovered": found is not None, "seconds": round(time.time() - t0, 2)}


def main(argv):
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--dx", type=float, nargs="+", default=[0])
    ap.add_argument("--dy", type=float, nargs="+", default=[0])
    ap.add_argument("--delta", type=float, nargs="+", required=True)
    ap.add_argument("--bits", type=int, default=512)
    ap.add_argument("--m", type=int, default=4)
    ap.add_argument("--t", type=int, default=1)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--budget", type=float, default=45.0)
    ap.add_argument("--out", default=os.path.join(_ROOT, "notes", "e8_b.jsonl"))
    a = ap.parse_args(argv)

    done = set()
    if os.path.exists(a.out):
        for line in open(a.out, encoding="utf-8"):
            if line.strip():
                r = json.loads(line)
                done.add((r.get("dx"), r.get("dy"), r["delta"], r["m"], r["t"], r["seed"]))

    for dx in a.dx:
        for dy in a.dy:
            for d in a.delta:
                key = (dx, dy, round(d, 4), a.m, a.t, a.seed)
                if key in done:
                    continue
                t0 = time.time()
                cmd = [sys.executable, "-c",
                       "import sys; sys.path.insert(0, %r); import scripts.e8_run as R; "
                       "import json; print(json.dumps(R._one(%r, %r, %r, %r, %r, %r, %r)))"
                       % (_ROOT, dx, dy, d, a.bits, a.m, a.t, a.seed)]
                try:
                    proc = subprocess.run(cmd, capture_output=True, text=True,
                                          timeout=a.budget)
                    lines = proc.stdout.strip().splitlines()
                    if not lines:                      # crashed before printing
                        raise RuntimeError((proc.stderr or "no output")[-300:])
                    rec = json.loads(lines[-1])
                except subprocess.TimeoutExpired:
                    rec = {"dx": dx, "dy": dy, "delta": round(d, 4), "bits": a.bits,
                           "m": a.m, "t": a.t, "seed": a.seed,
                           "root_inside": None, "analytic": None,
                           "recovered": None, "timeout": True,
                           "seconds": round(time.time() - t0, 2)}
                except Exception as exc:           # noqa: BLE001 - record, keep going
                    rec = {"dx": dx, "dy": dy, "delta": round(d, 4), "bits": a.bits,
                           "m": a.m, "t": a.t, "seed": a.seed,
                           "root_inside": None, "analytic": None,
                           "recovered": None, "timeout": False,
                           "error": str(exc)[-200:],
                           "seconds": round(time.time() - t0, 2)}
                with open(a.out, "a", encoding="utf-8") as fh:
                    fh.write(json.dumps(rec, sort_keys=True) + "\n")
                print(json.dumps(rec, sort_keys=True), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
