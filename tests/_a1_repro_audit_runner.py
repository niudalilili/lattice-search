"""A1 repro audit harness: one cell -> one JSON line, incremental on disk.

Single process, single thread, no multiprocessing. Each batch runs a bounded
number of cells (< 60 s) and appends immediately, so an interrupt loses at
most the cell in flight.
"""
import argparse
import json
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "notes", "repro-audit.jsonl")
SEEDS = (5, 11, 2024)
DELTAS = (0.20, 0.22, 0.24, 0.245, 0.25, 0.255)


def run_cell(seed, delta, m, t):
    """Run one e2_bd cell in a child process and parse its JSON line."""
    cmd = [sys.executable, os.path.join(ROOT, "repro", "e2_bd.py"),
           "--family", "bd_sublattice", "--bits", "512",
           "--delta", ("%.3f" % delta), "--m", str(m), "--t", str(t),
           "--seed", str(seed), "--no-record"]
    t0 = time.time()
    out = subprocess.run(cmd, capture_output=True, text=True, cwd=ROOT)
    wall = round(time.time() - t0, 3)
    line = ""
    for ln in out.stdout.splitlines():
        if ln.startswith("{"):
            line = ln
    if not line:
        return {"seed": seed, "delta": delta, "m": m, "t": t,
                "error": (out.stdout + out.stderr)[-500:], "wall": wall}
    rec = json.loads(line)
    rec["seed"] = seed
    rec["delta"] = delta
    rec["wall"] = wall
    return rec


def append(rec):
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(rec, ensure_ascii=False) + "\n")


def done():
    seen = set()
    if os.path.exists(OUT):
        with open(OUT, encoding="utf-8") as fh:
            for ln in fh:
                ln = ln.strip()
                if not ln:
                    continue
                try:
                    r = json.loads(ln)
                except ValueError:
                    continue
                seen.add((r.get("seed"), r.get("delta")))
    return seen


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, default=3)
    ap.add_argument("--t", type=int, default=0)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--batch-seconds", type=float, default=45.0)
    args = ap.parse_args()
    have = done() if args.resume else set()
    cells = [(s, d) for s in SEEDS for d in DELTAS]
    todo = [c for c in cells if (c[0], c[1]) not in have]
    print("cells to run: %d / %d" % (len(todo), len(cells)), flush=True)
    start = time.time()
    n = 0
    for seed, delta in todo:
        if time.time() - start > args.batch_seconds and n > 0:
            print("batch done (%d cells, %.1fs); rerun to continue"
                  % (n, time.time() - start), flush=True)
            return 3
        rec = run_cell(seed, delta, args.m, args.t)
        append(rec)
        n += 1
        print("  seed=%-4d delta=%.3f recovered=%-5s margin=%s dim=%s %.2fs"
              % (seed, delta, rec.get("recovered"), rec.get("margin"),
                 rec.get("dim"), rec.get("wall", 0)), flush=True)
    print("ALL DONE (%d cells, %.1fs)" % (n, time.time() - start), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())