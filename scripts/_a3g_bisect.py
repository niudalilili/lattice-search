"""delta_max(m, t) for the corrected bd_sublattice family (single process).

Audit trail: every bisection PROBE is flushed to JSONL immediately, so a 60 s
batch cap never loses a data point. Re-running resumes from the stored probes.
"""
import json
import os
import sys
import time

sys.path.insert(0, r"D:\Objet\2026\ai\rsa")
from lattice_search import bound, experiment, family_bd, instance as im, verify
from lattice_search.model import build_matrix

PROBES = r"D:\Objet\2026\ai\rsa\notes\probes_mt.jsonl"


def probe(m, t, delta, seed=1, bits=512, count=8):
    inst, sec = im.gen_rsa(bits=bits, delta=delta, seed=seed)
    shifts = family_bd.gen_bd(inst.N, inst.e, m=m, t=t)
    rows, monos = build_matrix(inst, shifts)
    margin = None
    try:
        ld = experiment.manual_log2_abs_det(rows, monos)
        margin = round(bound.SuccessCondition(
            len(rows), ld, inst.log2_e,
            max((s.e_power for s in shifts), default=0)).margin, 2)
    except Exception:
        pass
    got = verify.recover_factors(inst, rows, monos, count=count)
    ok = got is not None and got[0] * got[1] == inst.N
    polys, _ = verify._short_polys(inst, rows, monos, count=count)
    van = sum(1 for h in polys
              if verify.check_integer_root(h, sec.k, sec.p + sec.q))
    return {"m": m, "t": t, "delta": round(delta, 5), "dim": len(rows),
            "margin": margin, "n_vanishing": van, "n_polys": len(polys),
            "recovered": bool(ok), "seed": seed, "bits": bits}


def _load():
    out = {}
    if os.path.exists(PROBES):
        for line in open(PROBES, encoding="utf-8"):
            if line.strip():
                r = json.loads(line)
                out[(r["m"], r["t"], r["delta"], r["bits"])] = r
    return out


def cached_probe(cache, m, t, delta, bits=512):
    key = (m, t, round(delta, 5), bits)
    if key in cache:
        return cache[key]
    r = probe(m, t, delta, bits=bits)
    cache[key] = r
    with open(PROBES, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(r) + "\n")
        fh.flush()
    return r


def bisect_max(m, t, lo=0.20, hi=0.30, tol=1e-3, budget_s=110):
    """Largest delta with recovered=True, to tol. Stops early on the time budget."""
    cache = _load()
    t0 = time.time()
    while hi - lo > tol:
        if time.time() - t0 > budget_s:
            return None, "budget"
        mid = (lo + hi) / 2
        r = cached_probe(cache, m, t, mid)
        if r["recovered"]:
            lo = mid
        else:
            hi = mid
    return lo, "ok"


def main(argv):
    pairs = [(int(argv[0]), int(argv[1]))] if len(argv) > 1 else []
    if not pairs:
        pairs = [(m, t) for m in (3, 4, 5, 6) for t in (0, 1, 2, 3)]
    out_path = r"D:\Objet\2026\ai\rsa\notes\dmax_mt.jsonl"
    done = set()
    if os.path.exists(out_path):
        for line in open(out_path, encoding="utf-8"):
            if line.strip():
                r = json.loads(line)
                done.add((r["m"], r["t"]))
    t_start = time.time()
    for (m, t) in pairs:
        if (m, t) in done:
            continue
        if time.time() - t_start > 52:
            print("BATCH CAP")
            return 0
        dmax, why = bisect_max(m, t)
        if dmax is None:
            print("m=%d t=%d incomplete (%s), resume" % (m, t, why))
            return 0
        cache = _load()
        at = [v for (mm, tt, dd, bb), v in cache.items()
              if mm == m and tt == t and bb == 512 and abs(dd - round(dmax, 5)) < 1e-9]
        rec = {"m": m, "t": t, "delta_max": round(dmax, 4), "bits": 512,
               "margin_at": at[0]["margin"] if at else None,
               "van_at": at[0]["n_vanishing"] if at else None}
        with open(out_path, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
        print("m=%d t=%d delta_max=%.4f margin_at=%s van_at=%s (%.0fs)"
              % (m, t, dmax, rec["margin_at"], rec["van_at"],
                 time.time() - t_start))
    print("DONE")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))