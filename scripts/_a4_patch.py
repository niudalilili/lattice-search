import io
p = "scripts/frontier.py"
s = io.open(p, encoding="utf-8").read()
s = s.replace('ap.add_argument("--seed", type=int, default=1)',
              'ap.add_argument("--seed", type=int, nargs="+", default=[1],'
              ' help="one or several seeds per cell")')
s = s.replace('FAMILY = "bd_sublattice"\n\n\n', "")
s = s.replace('ap.add_argument("--bits", type=int, nargs="+", default=[512])',
              'ap.add_argument("--family", default="bd_sublattice")\n    '
              'ap.add_argument("--bits", type=int, nargs="+", default=[512])')
s = s.replace("    bits, delta, m, t, seed = job\n    from repro import e2_bd",
              "    bits, delta, m, t, seed, family = job\n    from repro import e2_bd")
s = s.replace("e2_bd.run_one(FAMILY, bits=bits", "e2_bd.run_one(family, bits=bits")
s = s.replace('            "seed": seed,\n            "dim": res["dim"]',
              '            "seed": seed, "family": family,\n            "dim": res["dim"]')
s = s.replace('            "seed": seed,\n            "dim": None',
              '            "seed": seed, "family": family,\n            "dim": None')
s = s.replace("def _job_row(job):\n    bits, delta, m, t, seed = job",
              "def _job_row(job):\n    bits, delta, m, t, seed, family = job")
s = s.replace('return {"bits": bits, "delta": delta, "m": m, "t": t, "seed": seed}',
              'return {"bits": bits, "delta": delta, "m": m, "t": t,\n            "seed": seed, "family": family}')
s = s.replace('return "%d|%.3f|%d|%d|%d" % (r["bits"], r["delta"], r["m"], r["t"], r["seed"])',
              'return "%d|%.3f|%d|%d|%d|%s" % (r["bits"], r["delta"], r["m"], r["t"],\n                                 r["seed"], r.get("family", ""))')
s = s.replace("jobs = build_grid(args.bits, deltas, args.m, args.t, args.seed)",
              "jobs = [(b, d, m, t, s, args.family)\n            for (b, d, m, t, s) in build_grid(args.bits, deltas, args.m, args.t, args.seed)]")
s = s.replace('out.append("| family | `%s` |" % FAMILY)', 'out.append("| family | `%s` |" % args.family)')
io.open(p, "w", encoding="utf-8").write(s)
print("patched")
