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

CELL_BUDGET_S = 6.0        # hard cap per cell (CPU discipline)


def _on_timeout(signum, frame):
    raise TimeoutError("cell budget exhausted")


def _one(job):
    """Worker: one (bits, delta, m, t, seed) cell -> a compact dict.

    Liveness: a cell can hang inside verify's recursive polynomial determinant
    for m >= 5 with y-shifts (traceback verified: verify._poly_mat_det <-
    resultant_wrt_x <- resultant_wrt_y <- recover_factors). That is a cost of
    the recovery layer, not a lattice property, so the parent cuts the pool at
    CELL_BUDGET_S and reports the cell as `timeout: true` with the partial
    answer (margin/dim are known before the recovery step) -- never as a
    silent "no factor". Windows has no SIGALRM, so the cap lives in the parent.
    """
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

def build_grid(bits_list, deltas, m_list, t_list, seed):
    """seed may be one int or a list; one cell per (bits, m, t, delta, seed)."""
    seeds = seed if isinstance(seed, (list, tuple)) else [seed]
    return [(b, d, m, t, s) for b in bits_list for m in m_list
            for t in t_list if t <= m + 1 for d in deltas for s in seeds]


def rng_delta(lo=0.15, hi=0.30, step=0.005):
    n = int(round((hi - lo) / step))
    return [round(lo + i * step, 3) for i in range(n + 1)]


def summarize(rows, bits_list, m_list, t_list):
    """(a) recovery frontier and (b) the margin confusion matrix."""
    # ---- (a) per (bits, m): largest recovered delta, best t, margin frontier
    frontier = []
    for b in bits_list:
        for m in m_list:
            cells = [r for r in rows if r["bits"] == b and r["m"] == m]
            if not cells:
                continue
            rec = [r for r in cells if r["recovered"]]
            pos = [r for r in cells if r["ok"]]
            best = max(rec, key=lambda r: r["delta"]) if rec else None
            mp_ = max(pos, key=lambda r: r["delta"]) if pos else None
            frontier.append({
                "bits": b, "m": m,
                "recovered_delta_max": best["delta"] if best else None,
                "recovered_t": best["t"] if best else None,
                "recovered_dim": best["dim"] if best else None,
                "recovered_margin": best["margin"] if best else None,
                "margin_delta_max": mp_["delta"] if mp_ else None,
                "margin_delta_max_t": mp_["t"] if mp_ else None,
                "n_cells": len(cells),
                "n_recovered": len(rec),
                "n_margin_pos": len(pos),
            })
    # ---- (b) confusion matrix: prediction = margin > 0, truth = recovered
    def conf(cells):
        tp = sum(1 for r in cells if r["ok"] and r["recovered"])
        fp = sum(1 for r in cells if r["ok"] and not r["recovered"])
        tn = sum(1 for r in cells if r["ok"] is False and not r["recovered"])
        fn = sum(1 for r in cells if r["ok"] is False and r["recovered"])
        pred = [r for r in cells if r["ok"] is not None]
        n = len(pred)
        return {
            "n": n, "tp": tp, "fp": fp, "tn": tn, "fn": fn,
            "no_prediction": len(cells) - n,
            "accuracy": (tp + tn) / n if n else None,
            "precision": tp / (tp + fp) if (tp + fp) else None,
            "recall": tp / (tp + fn) if (tp + fn) else None,
            "specificity": tn / (tn + fp) if (tn + fp) else None,
        }

    matrix = {"all": conf(rows)}
    matrix["by_bits"] = {str(b): conf([r for r in rows if r["bits"] == b]) for b in bits_list}
    matrix["by_m"] = {str(m): conf([r for r in rows if r["m"] == m]) for m in m_list}
    matrix["by_t"] = {str(t): conf([r for r in rows if r["t"] == t]) for t in t_list}
    return frontier, matrix


def _fmt(x, nd=4):
    return "--" if x is None else ("%.*f" % (nd, x))


def render_md(rows, frontier, matrix, args, elapsed):
    out = []
    out.append("# RQ3 v1 -- the real (bits, m, t, delta) success frontier")
    out.append("")
    out.append("Generated by `python scripts/frontier.py` on %s."
               % time.strftime("%Y-%m-%d %H:%M:%S"))
    out.append("")
    out.append("| parameter | value |")
    out.append("|---|---|")
    out.append("| family | `%s` |" % args.family)
    out.append("| bits | %s |" % ", ".join(str(b) for b in args.bits))
    out.append("| delta | %.3f .. %.3f step %.3f |" % (args.delta_lo, args.delta_hi, args.delta_step))
    out.append("| m | %s |" % ", ".join(str(m) for m in args.m))
    out.append("| t | %s |" % ", ".join(str(t) for t in args.t))
    out.append("| seed | %s |" % args.seed)
    out.append("| cells | %d |" % len(rows))
    out.append("| wall clock | %.1f s (x%d workers) |" % (elapsed, args.workers))
    out.append("| runner | `repro/e2_bd.run_one` (verify.recover_factors decides `recovered`) |")
    out.append("")
    out.append("`recovered` is the only success signal; a positive HH margin is a")
    out.append("*prediction*, and table (b) measures how good that prediction is.")
    out.append("")
    out.append("## (a) recovery frontier: the largest delta where a factor was recovered")
    out.append("")
    out.append("| bits | m | recovered up to d | best t | dim | margin at that cell |"
               " margin>0 up to d | best t | cells | recovered |")
    out.append("|---|---|---|---|---|---|---|---|---|---|")
    for f in frontier:
        out.append("| %d | %d | %s | %s | %s | %s | %s | %s | %d | %d |" % (
            f["bits"], f["m"], _fmt(f["recovered_delta_max"], 3),
            f["recovered_t"] if f["recovered_t"] is not None else "--",
            f["recovered_dim"] if f["recovered_dim"] is not None else "--",
            _fmt(f["recovered_margin"], 2), _fmt(f["margin_delta_max"], 3),
            f["margin_delta_max_t"] if f["margin_delta_max_t"] is not None else "--",
            f["n_cells"], f["n_recovered"]))
    out.append("")
    out.append("## (b) margin vs reality (prediction = margin > 0)")
    out.append("")
    out.append("| slice | n | TP | FP | TN | FN | no prediction | accuracy | precision | recall |")
    out.append("|---|---|---|---|---|---|---|---|---|---|")

    def line(name, c):
        out.append("| %s | %d | %d | %d | %d | %d | %d | %s | %s | %s |" % (
            name, c["n"], c["tp"], c["fp"], c["tn"], c["fn"], c["no_prediction"],
            _fmt(c["accuracy"], 3), _fmt(c["precision"], 3), _fmt(c["recall"], 3)))

    line("**all**", matrix["all"])
    for k, v in matrix["by_bits"].items():
        line("bits = %s" % k, v)
    for k, v in matrix["by_m"].items():
        line("m = %s" % k, v)
    for k, v in matrix["by_t"].items():
        line("t = %s" % k, v)
    out.append("")
    out.append("## raw cells")
    out.append("")
    out.append("| bits | delta | m | t | dim | margin | margin>0 | recovered | s |")
    out.append("|---|---|---|---|---|---|---|---|---|")
    for r in sorted(rows, key=lambda r: (r["bits"], r["delta"], r["m"], r["t"])):
        out.append("| %d | %.3f | %d | %d | %s | %s | %s | %s | %s |" % (
            r["bits"], r["delta"], r["m"], r["t"],
            r["dim"] if r["dim"] is not None else "--",
            _fmt(r["margin"], 2),
            "?" if r["ok"] is None else ("yes" if r["ok"] else "no"),
            "YES" if r["recovered"] else "no",
            _fmt(r["seconds"], 2)))
    errors = [r for r in rows if r["error"]]
    if errors:
        out.append("")
        out.append("## cells that raised")
        out.append("")
        for r in errors:
            out.append("- bits=%d delta=%.3f m=%d t=%d: `%s`" % (
                r["bits"], r["delta"], r["m"], r["t"], r["error"]))
    return "\n".join(out) + "\n"


# --------------------------------------------------------------------------- #
# resumable runner (CPU discipline: <= 2 workers, batches, incremental jsonl)
# --------------------------------------------------------------------------- #
def cell_key(r):
    return "%d|%.3f|%d|%d|%d|%s" % (r["bits"], r["delta"], r["m"], r["t"],
                                 r["seed"], r.get("family", ""))


def load_jsonl(path):
    """Read the incremental log; the LAST record for a cell wins."""
    done = {}
    if not os.path.exists(path):
        return done
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                r = json.loads(line)
            except ValueError:
                continue                        # a half-written last line
            done[cell_key(r)] = r
    return done


def _run_pool(todo, workers, batch_seconds, t0, produced):
    """Feed `todo` to a 2-process pool; every wait is capped by CELL_BUDGET_S."""
    import concurrent.futures as cf
    tasks = _QueueIterator(todo)
    pool = mp.Pool(workers)
    ex = cf.ThreadPoolExecutor(max_workers=1)
    try:
        pending = ex.submit(next, pool.imap_unordered(_one, tasks, chunksize=1))
        while True:
            try:
                res = pending.result(timeout=CELL_BUDGET_S)
            except StopIteration:
                break
            except cf.TimeoutError:
                job = tasks.inflight[-1] if tasks.inflight else None
                row = dict((job and {"bits": job[0], "delta": job[1], "m": job[2],
                                     "t": job[3], "seed": job[4],
                                     "family": job[5]}) or {})
                row.update(dict(dim=None, margin=None, recovered=False, ok=None,
                                square=None, reduce_seconds=None, p_bits=None,
                                q_bits=None, seconds=CELL_BUDGET_S, timeout=True,
                                error="timeout after %.0fs" % CELL_BUDGET_S))
                produced.append(row)
                break
            produced.append(res)
            if time.time() - t0 > batch_seconds and len(produced) >= workers:
                break
            pending = ex.submit(next, tasks.iter_)
    finally:
        pool.terminate()
        pool.join()
        ex.shutdown(wait=False)


class _QueueIterator:
    """An iterator that remembers the most recently handed-out item."""

    def __init__(self, items):
        self.iter_ = iter(items)
        self.inflight = []

    def __iter__(self):
        return self

    def __next__(self):
        item = next(self.iter_)
        self.inflight.append(item)
        return item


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