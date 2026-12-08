"""RQ3 v1 -- the real (bits, m, t, delta) success frontier (docs/施工文档.md §6 E2/E8).

Runs repro/e2_bd.run_one over
    bits   in {256, 512, 1024}
    delta  in [0.15, 0.30] step 0.005
    m      in {2, 3, 4, 5, 6}
    t      in {0, 1, 2}
and records (recovered, margin, dim, seconds) for every cell.

    python scripts/frontier.py                    # full grid, writes notes/frontier.md
    python scripts/frontier.py --quick            # 1/3 grid, for a developer loop
    python scripts/frontier.py --jobs 8 --workers 8

Two tables are reported:
  (a) the largest delta at which a factor was actually recovered, per
      (bits, m) with the best t, next to the largest delta with margin > 0;
  (b) the HH-margin confusion matrix (TP/FP/TN/FN) overall and per family
      parameter block, which is where the margin is known to be necessary but
      not sufficient.

Honesty rules:
  * "recovered" is only what verify.recover_factors reported -- a positive
    margin never counts as success on its own (that is the whole point of the
    FP row);
  * a cell whose margin is unknown (rectangular/singular basis) is counted as
    "no prediction" and excluded from the confusion matrix, never as a
    negative;
  * every cell is written to the raw table, so any subset can be re-checked.
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import os
import signal
import sys
import time

HAS_SIGNAL = hasattr(signal, "SIGALRM")

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

CELL_BUDGET_S = float(os.environ.get("CELL_BUDGET_S", "25"))  # hard cap per cell


def _on_timeout(signum, frame):
    raise TimeoutError("cell budget exhausted")


def _one(job):
    """One cell -> a compact dict. Never hangs: the pool is per cell."""
    bits, delta, m, t, seed, family = job
    from repro import e2_bd
    t0 = time.time()
    try:
        res = e2_bd.run_one(family, bits=bits, delta=delta, m=m, t=t, seed=seed)
        return {
            "bits": bits, "delta": delta, "m": m, "t": t, "seed": seed,
            "family": family,
            "dim": res["dim"], "margin": res["margin"],
            "recovered": bool(res["recovered"]),
            "ok": bool(res["margin"] > 0) if res["margin"] is not None else None,
            "square": res["square"], "reduce_seconds": res["reduce_seconds"],
            "p_bits": res["p_bits"], "q_bits": res["q_bits"],
            "seconds": round(time.time() - t0, 3), "timeout": False, "error": None,
        }
    except Exception as exc:            # noqa: BLE001 - a bad cell must not stop the grid
        return {
            "bits": bits, "delta": delta, "m": m, "t": t, "seed": seed,
            "family": family,
            "dim": None, "margin": None, "recovered": False, "ok": None,
            "square": None, "reduce_seconds": None, "p_bits": None, "q_bits": None,
            "seconds": round(time.time() - t0, 3), "timeout": False,
            "error": "%s: %s" % (type(exc).__name__, exc),
        }


def _timeout_row(job, why="timeout"):
    row = dict({"bits": job[0], "delta": job[1], "m": job[2], "t": job[3],
                "seed": job[4], "family": job[5]} if job else {})
    row.update(dict(dim=None, margin=None, recovered=False, ok=None,
                    square=None, reduce_seconds=None, p_bits=None, q_bits=None,
                    seconds=CELL_BUDGET_S, timeout=True,
                    error="%s after %.0fs" % (why, CELL_BUDGET_S)))
    return row


def run_in_worker(job, timeout):
    """Child-process entry point (one pool task = one cell)."""
    return _one(job)

def _run_pool(todo, workers, batch_seconds, t0, produced):
    """Run at most `workers` cells, each in its OWN child process.

    One pool per cell is not laziness: with a shared pool, a cell that wedges
    inside verify's recursive resultant makes the pool pipe unreadable forever
    (measured: Process.wait / read blocks past terminate()). A fresh try-Process
    per cell can simply be killed at CELL_BUDGET_S, so the grid never stalls and
    a wedged cell is reported as timeout=True instead of hanging the run.
    """
    jobs = list(todo)
    # run in waves of `workers` so we never exceed the CPU quota
    idx = 0
    while idx < len(jobs):
        wave = jobs[idx:idx + workers]
        idx += len(wave)
        procs = []
        for job in wave:
            q = mp.Queue()
            p = mp.Process(target=_cell_main, args=(job, q))
            p.start()
            procs.append((job, p, q))
        deadline = time.time() + CELL_BUDGET_S
        for job, p, q in procs:
            try:
                res = q.get(timeout=max(0.1, deadline - time.time()))
            except Exception:
                res = _timeout_row(job)
            produced.append(res)
            if p.is_alive():
                p.terminate()
                p.join(2)
            else:
                p.join()
            try:
                q.close()
            except Exception:
                pass
        if time.time() - t0 > batch_seconds:
            return


def _cell_main(job, q):
    """Child: run one cell, push the dict, always exit."""
    try:
        q.put(_one(job))
    except Exception as exc:            # noqa: BLE001
        q.put(dict(_timeout_row(job, why="crashed"), error=repr(exc)))
    finally:
        q.close()

def run_batches(jobs, jsonl, workers=2, batch_seconds=45.0, max_batches=None):
    """Run `jobs` in time-boxed batches, appending every cell to `jsonl`.

    Each batch uses at most 2 processes and stops submitting after
    `batch_seconds`, so no single call ties a core down for minutes. Every
    finished cell is flushed and fsynced immediately, which is what makes the
    run resumable: re-running picks up exactly the cells still missing.
    """
    done = load_jsonl(jsonl)
    done_keys = set(done)
    todo = [j for j in jobs if cell_key(_job_row(j)) not in done_keys]
    print("resume: %d of %d cells already on disk, %d to do"
          % (len(jobs) - len(todo), len(jobs), len(todo)), flush=True)
    os.makedirs(os.path.dirname(jsonl), exist_ok=True)
    batches = 0
    while todo and (max_batches is None or batches < max_batches):
        # Cells already recorded as timeouts are skipped: retrying a wedged
        # resultant just burns the same CELL_BUDGET_S again (measured: 25s per
        # attempt). They stay on disk as timeout=True and are counted as
        # "no verdict", never as failures.
        done = load_jsonl(jsonl)
        done_keys = set(done)
        todo = [j for j in todo if cell_key(_job_row(j)) not in done_keys]
        if not todo:
            break
        batches += 1
        t0 = time.time()
        produced = []
        if workers <= 1:
            for job in todo:
                if time.time() - t0 > batch_seconds and produced:
                    break
                produced.append(_one(job))
        else:
            # Run with a hard per-cell budget: on expiry the whole pool is
            # killed (Windows cannot interrupt a wedged child) and the wedged
            # cell is recorded as a timeout instead of vanishing.
            pair = _run_pool(todo, workers, batch_seconds, t0, produced)
        with open(jsonl, "a", encoding="utf-8") as fh:
            for r in produced:
                r.pop("restart", None)
                fh.write(json.dumps(r, sort_keys=True) + "\n")
                done_keys.add(cell_key(r))
            fh.flush()
            os.fsync(fh.fileno())
        todo = [j for j in todo if cell_key(_job_row(j)) not in done_keys]
        print("  batch %d: +%d cells (%.1fs), %d left"
              % (batches, len(produced), time.time() - t0, len(todo)), flush=True)
    return load_jsonl(jsonl), len(todo)

def _job_row(job):
    bits, delta, m, t, seed, family = job
    return {"bits": bits, "delta": delta, "m": m, "t": t,
            "seed": seed, "family": family}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--family", default="bd_sublattice")
    ap.add_argument("--bits", type=int, nargs="+", default=[512])
    ap.add_argument("--m", type=int, nargs="+", default=[2, 3, 4, 5, 6])
    ap.add_argument("--t", type=int, nargs="+", default=[0, 1, 2])
    ap.add_argument("--delta-lo", type=float, default=0.20)
    ap.add_argument("--delta-hi", type=float, default=0.30)
    ap.add_argument("--delta-step", type=float, default=0.005)
    ap.add_argument("--seed", type=int, nargs="+", default=[1, 2, 3], help="one or several seeds per cell")
    ap.add_argument("--workers", type=int, default=2, choices=[1, 2],
                    help="CPU discipline: never more than 2")
    ap.add_argument("--batch-seconds", type=float, default=45.0)
    ap.add_argument("--max-batches", type=int, default=None,
                    help="stop after N batches (each <= batch-seconds)")
    ap.add_argument("--resume-jsonl", default=os.path.join(_ROOT, "notes", "frontier.jsonl"))
    ap.add_argument("--out", default=os.path.join(_ROOT, "notes", "frontier.md"))
    ap.add_argument("--json-out", default=os.path.join(_ROOT, "notes", "frontier.json"))
    ap.add_argument("--report-only", action="store_true",
                    help="rebuild the tables from the jsonl without running anything")
    args = ap.parse_args(argv)

    deltas = rng_delta(args.delta_lo, args.delta_hi, args.delta_step)
    jobs = [(b, d, m, t, s, args.family)
            for (b, d, m, t, s) in build_grid(args.bits, deltas, args.m, args.t, args.seed)]
    t0 = time.time()
    if args.report_only:
        done, left = load_jsonl(args.resume_jsonl), None
    else:
        print("frontier: %d cells (bits=%s, %d deltas, m=%s, t=%s), %d workers"
              % (len(jobs), args.bits, len(deltas), args.m, args.t, args.workers),
              flush=True)
        done, left = run_batches(jobs, args.resume_jsonl, workers=args.workers,
                                 batch_seconds=args.batch_seconds,
                                 max_batches=args.max_batches)
    elapsed = time.time() - t0

    wanted = {cell_key(_job_row(j)) for j in jobs}
    rows = [r for k, r in done.items() if k in wanted]
    if left:
        print("NOTE: %d cells still missing; the tables below cover %d/%d"
              % (left, len(rows), len(jobs)), flush=True)
    frontier, matrix = summarize(rows, args.bits, args.m, args.t)
    md = render_md(rows, frontier, matrix, args, elapsed)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        fh.write(md)
    with open(args.json_out, "w", encoding="utf-8") as fh:
        json.dump({"rows": rows, "frontier": frontier, "matrix": matrix}, fh, indent=1)
    print("wrote %s and %s" % (args.out, args.json_out), flush=True)
    print("total wall clock: %.1f s" % elapsed)


if __name__ == "__main__":
    main()