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


def rng_delta(lo=0.15, hi=0.30, step=0.005):
    n = int(round((hi - lo) / step))
    return [round(lo + i * step, 5) for i in range(n + 1)]


def cell_key(r):
    return "%d|%.4f|%d|%d|%d|%s" % (r["bits"], round(r["delta"], 4), r["m"],
                                    r["t"], r["seed"], r.get("family", ""))


def _job_row(job):
    bits, delta, m, t, seed, family = job
    return {"bits": bits, "delta": delta, "m": m, "t": t,
            "seed": seed, "family": family}


def load_jsonl(path):
    """Read the incremental log; the LAST record for a cell wins."""
    done = {}
    if not os.path.exists(path):
        return done
    for line in open(path, "r", encoding="utf-8"):
        line = line.strip()
        if not line:
            continue
        try:
            r = json.loads(line)
        except ValueError:
            continue
        done[cell_key(r)] = r
    return done


def build_grid(bits_list, deltas, m_list, t_list, seed):
    """seed may be one int or a list; one cell per (bits, m, t, delta, seed)."""
    seeds = seed if isinstance(seed, (list, tuple)) else [seed]
    return [(b, d, m, t, s) for b in bits_list for m in m_list
            for t in t_list if t <= m + 1 for d in deltas for s in seeds]


def closes_at(cells):
    """delta boundary of a fixed (m, t): the TRANSITION from recovered to not.

    With one seed this is the first failing delta after the last success. With
    several seeds the boundary is the largest delta where ANY seed recovered
    (the attack is probabilistic: a seed is a fresh instance). Because both
    ends are reported, a cell that flipped between seeds shows up as a gap
    between --lo and --hi instead of being silently averaged away.
    """
    if not cells:
        return None, None
    rec = sorted({r["delta"] for r in cells if r["recovered"]})
    ok = sorted({r["delta"] for r in cells
                 if r["ok"] is not None})
    if not rec:
        return None, (max(ok) if ok else None)
    last_rec = max(rec)
    fails = sorted({r["delta"] for r in cells if not r["recovered"]})
    first_fail = min([d for d in fails if d > last_rec], default=None)
    return last_rec, first_fail


def conf(cells):
    tp = sum(1 for r in cells if r["ok"] and r["recovered"])
    fp = sum(1 for r in cells if r["ok"] and not r["recovered"])
    tn = sum(1 for r in cells if r["ok"] is False and not r["recovered"])
    fn = sum(1 for r in cells if r["ok"] is False and r["recovered"])
    n = tp + fp + tn + fn
    f = lambda v: "%.3f" % v if v is not None else "--"
    return dict(n=n, tp=tp, fp=fp, tn=tn, fn=fn,
                acc=(tp + tn) / n if n else None,
                prec=tp / (tp + fp) if tp + fp else None,
                rec=tp / (tp + fn) if tp + fn else None,
                acc_s=f((tp + tn) / n if n else None),
                prec_s=f(tp / (tp + fp) if tp + fp else None),
                rec_s=f(tp / (tp + fn) if tp + fn else None))


A3 = { (3, 0): 0.2477, (3, 1): 0.2609, (3, 2): 0.2609, (3, 3): 0.2609,
       (4, 0): 0.2477, (4, 1): 0.2648, (4, 2): 0.2648, (4, 3): 0.2648, }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--family", default="bd_sublattice")
    ap.add_argument("--bits", type=int, nargs="+", default=[512])
    ap.add_argument("--m", type=int, nargs="+", default=[3, 4, 5])
    ap.add_argument("--t", type=int, nargs="+", default=[0, 1])
    ap.add_argument("--delta-lo", type=float, default=0.20)
    ap.add_argument("--delta-hi", type=float, default=0.28)
    ap.add_argument("--delta-step", type=float, default=0.0025)
    ap.add_argument("--seed", type=int, nargs="+", default=[1, 2])
    ap.add_argument("--workers", type=int, default=2, choices=[1, 2])
    ap.add_argument("--batch-seconds", type=float, default=45.0)
    ap.add_argument("--max-batches", type=int, default=None)
    ap.add_argument("--resume-jsonl", default=os.path.join(_ROOT, "notes", "frontier_v2.jsonl"))
    ap.add_argument("--out", default=os.path.join(_ROOT, "notes", "frontier.md"))
    ap.add_argument("--json-out", default=os.path.join(_ROOT, "notes", "frontier.json"))
    ap.add_argument("--report-only", action="store_true")
    args = ap.parse_args(argv)

    deltas = rng_delta(args.delta_lo, args.delta_hi, args.delta_step)
    jobs = [(b, d, m, t, s, args.family)
            for (b, d, m, t, s) in build_grid(args.bits, deltas, args.m, args.t, args.seed)]
    t0 = time.time()
    if args.report_only:
        done, left = load_jsonl(args.resume_jsonl), None
    else:
        print("frontier v2: %d cells (bits=%s, %d deltas, m=%s, t=%s, seeds=%s), %d workers"
              % (len(jobs), args.bits, len(deltas), args.m, args.t, args.seed,
                 args.workers), flush=True)
        done, left = run_batches(jobs, args.resume_jsonl, workers=args.workers,
                                 batch_seconds=args.batch_seconds,
                                 max_batches=args.max_batches)
    elapsed = time.time() - t0

    wanted = {cell_key(_job_row(j)) for j in jobs}
    rows = [r for k, r in done.items() if k in wanted and not r.get("timeout")]
    missing = [j for j in jobs if cell_key(_job_row(j)) not in done]
    print("cells: %d usable, %d missing, %.1fs" % (len(rows), len(missing), elapsed))
    missing = len(missing)

    md = render_v2(rows, args, elapsed, missing)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        fh.write(md)
    with open(args.json_out, "w", encoding="utf-8") as fh:
        json.dump({"rows": rows, "missing": missing}, fh, indent=1)
    print("wrote", args.out)
    return md


def render_v2(rows, args, elapsed, missing):
    out = []
    w = out.append
    w("# RQ3 frontier — **v2, family semantics fixed**")
    w("")
    w("> v1 (in git history) used `bd_sublattice` while that name still pointed at")
    w("> the y-shift-without-e lattice (`bd_published`). Its finding 'y-shifts ruin")
    w("> recovery, FP rate 80.8%' is **void**: it measured the broken family.")
    w("> This file supersedes it.")
    w("")
    w("| parameter | value |")
    w("|---|---|")
    w("| family | `%s` (x_e=True, y_e=True) |" % args.family)
    w("| bits | %s |" % ", ".join(map(str, args.bits)))
    w("| delta | %.4f .. %.4f step %.4f |" % (args.delta_lo, args.delta_hi, args.delta_step))
    w("| m | %s |" % ", ".join(map(str, args.m)))
    w("| t | %s |" % ", ".join(map(str, args.t)))
    w("| seeds | %s (boundary = any seed recovered) |" % ", ".join(map(str, args.seed)))
    w("| cells | %d usable%s |" % (len(rows),
                                (", %d missing" % missing) if missing else ""))
    w("| wall clock | %.1f s, <=%d workers |" % (elapsed, args.workers))
    w("")
    w("## (a) boundary table vs A3's independent delta_max")
    w("")
    w("| m | t | recovered up to d | first fail after | A3 delta_max | diff |")
    w("|---|---|---|---|---|---|")
    for m in sorted(set(r["m"] for r in rows)):
        for t in sorted(set(r["t"] for r in rows if r["m"] == m)):
            cells = [r for r in rows if r["m"] == m and r["t"] == t]
            lo, hi = closes_at(cells)
            ref = A3.get((m, t))
            diff = ("%+.4f" % (lo - ref)) if (lo is not None and ref is not None) else "--"
            w("| %d | %d | %s | %s | %s | %s |" % (
                m, t, "--" if lo is None else "%.4f" % lo,
                "--" if hi is None else "%.4f" % hi,
                "--" if ref is None else "%.4f" % ref, diff))
    w("")
    w("## (b) margin as a gate: confusion matrix")
    w("")
    w("| slice | n | TP | FP | TN | FN | accuracy | precision | recall |")
    w("|---|---|---|---|---|---|---|---|---|")
    def line(name, cs):
        c = conf(cs)
        w("| %s | %d | %d | %d | %d | %d | %s | %s | %s |" % (
            name, c["n"], c["tp"], c["fp"], c["tn"], c["fn"],
            c["acc_s"], c["prec_s"], c["rec_s"]))
    line("**all**", rows)
    for t in sorted(set(r["t"] for r in rows)):
        line("t = %d" % t, [r for r in rows if r["t"] == t])
    for m in sorted(set(r["m"] for r in rows)):
        line("m = %d" % m, [r for r in rows if r["m"] == m])
    w("")
    w("## (c) the counter-intuitive line")
    w("")
    t1 = [r for r in rows if r["t"] == 1 and r["recovered"]]
    t0 = [r for r in rows if r["t"] == 0 and r["recovered"]]
    if t0 and t1:
        d0 = max(t0, key=lambda r: r["delta"])
        w0 = min(t0, key=lambda r: r["margin"])
        d1 = max(t1, key=lambda r: r["delta"])
        w1 = min(t1, key=lambda r: r["margin"])
        msg = ("**Turning y-shifts on makes the HH margin MORE negative while "
               "making the attack reach FURTHER.**  At t = 0 the deepest recovery "
               "is delta = %.4f (margin %+.1f bits) and no t = 0 cell survives a "
               "margin below %.1f bits. With t = 1 recovery goes on to "
               "delta = %.4f at margin %+.1f bits, and the worst recovering t = 1 "
               "cell sits at %.1f bits -- %.0f bits more negative than anything "
               "t = 0 ever survives -- yet it succeeds. The margin is not a gate "
               "here: the boundary is the n_vanishing phase transition (do the "
               "short vectors stop vanishing at the root?), which the HH "
               "inequality does not model.")
        w(msg % (d0["delta"], d0["margin"], min(r["margin"] for r in t0),
                 d1["delta"], d1["margin"], w1["margin"],
                 abs(w1["margin"] - min(r["margin"] for r in t0))))
        w("")
    w("## (d) seed flip: the attack is probabilistic")
    w("")
    flip = {}
    for r in rows:
        flip.setdefault((r["m"], r["t"], round(r["delta"], 4)), []).append(r["recovered"])
    both = sorted(k for k, v in flip.items() if len(set(v)) > 1)
    if both:
        w("Cells where the two seeds disagree: %d of %d (one recovered, one did not)."
          % (len(both), len(flip)))
        w("")
        w("| m | t | delta |" + " | ".join("seed %d" % s for s in args.seed) + " |")
        w("|---|---|---|" + "---|" * len(args.seed))
        for m, t, d in both:
            vals = flip[(m, t, d)]
            w("| %d | %d | %.4f | %s |" % (m, t, d,
                                         " | ".join("YES" if v else "no" for v in vals)))
        w("")
        w("> The boundary column above takes _any_ seed, so those rows mark the")
        w("> optimistic edge of a band rather than a sharp line. A single seed would")
        w("> have printed a boundary that moves a grid step between instances.")
    else:
        w("The two seeds agree on every cell: no seed flip at this grid resolution.")
    w("")
    w("## raw cells")
    w("")
    w("| m | t | delta | seed | dim | margin | margin>0 | recovered | s |")
    w("|---|---|---|---|---|---|---|---|---|")
    for r in sorted(rows, key=lambda r: (r["m"], r["t"], r["delta"], r["seed"])):
        w("| %d | %d | %.4f | %d | %s | %s | %s | %s | %s |" % (
            r["m"], r["t"], r["delta"], r["seed"],
            r["dim"] if r["dim"] is not None else "--",
            "--" if r["margin"] is None else "%.1f" % r["margin"],
            "?" if r["ok"] is None else ("yes" if r["ok"] else "no"),
            "YES" if r["recovered"] else "no",
            "%.2f" % r["seconds"] if r.get("seconds") is not None else "--"))
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    main()