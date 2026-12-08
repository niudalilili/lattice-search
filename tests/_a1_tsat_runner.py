"""A1 t-saturation audit: independent replication of "t >= 2 saturates".

Single process, single thread, no multiprocessing. One cell per line,
appended immediately, so the run is resumable and an interrupt loses at most
one point.
"""
import argparse
import json
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from repro.e2_bd import run_one  # noqa: E402

OUT = os.path.join(ROOT, "notes", "t-saturation-audit.jsonl")
BITS = (256, 512)
SEEDS = (3, 7)
TS = (0, 1, 2, 3)
M = 4


def deltas():
    n = 0
    while True:
        d = round(0.24 + 0.0025 * n, 6)
        if d > 0.265 + 1e-9:
            return
        yield d
        n += 1


def key(r):
    return (r.get("seed"), r.get("delta"), r.get("m"), r.get("t"))


def load_done():
    seen = set()
    if os.path.exists(OUT):
        with open(OUT, encoding="utf-8") as fh:
            for ln in fh:
                ln = ln.strip()
                if not ln:
                    continue
                try:
                    seen.add(key(json.loads(ln)))
                except ValueError:
                    continue
    return seen


def append(rec):
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(rec, ensure_ascii=False) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--budget", type=float, default=240.0,
                    help="soft wall-clock budget in seconds (default 240)")
    args = ap.parse_args()
    have = load_done()
    todo = [(b, s, t, d) for b in BITS for s in SEEDS for t in TS for d in deltas()
            if (s, d, M, t) not in have]
    print("cells to run: %d" % len(todo), flush=True)
    t0 = time.time()
    n = 0
    for bits, seed, t, d in todo:
        if time.time() - t0 > args.budget and n:
            print("budget reached (%d cells, %.1fs); rerun to continue"
                  % (n, time.time() - t0), flush=True)
            return 3
        s0 = time.time()
        try:
            r = run_one("bd_sublattice", bits=bits, delta=d, m=M, t=t, seed=seed)
            rec = {"bits": bits, "seed": seed, "m": M, "t": t, "delta": d,
                   "dim": r["dim"], "margin": r["margin"],
                   "recovered": r["recovered"], "square": r.get("square"),
                   "notes": r.get("notes", ""),
                   "reduce_seconds": r.get("reduce_seconds")}
        except Exception as exc:  # noqa: BLE001 - record and keep going
            rec = {"bits": bits, "seed": seed, "m": M, "t": t, "delta": d,
                   "error": "%s: %s" % (type(exc).__name__, exc)}
        rec["wall"] = round(time.time() - s0, 3)
        append(rec)
        n += 1
        print("  %3db seed=%-2d t=%d d=%.4f dim=%s mg=%s rec=%s %.2fs"
              % (bits, seed, t, d, rec.get("dim"), rec.get("margin"),
                 rec.get("recovered"), rec["wall"]), flush=True)
    print("ALL DONE (%d cells, %.1fs)" % (n, time.time() - t0), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())