# lattice-search

**A reproducible construction-search framework for RSA small-private-exponent attacks
(Coppersmith / Boneh–Durfee), and a measured answer to how far the classical lattice
attacks actually reach.**

![tests](https://img.shields.io/badge/tests-441%20passing-brightgreen)
![python](https://img.shields.io/badge/python-3.11%2B-blue)
![license](https://img.shields.io/badge/license-MIT-lightgrey)

---

## What this is

RSA small-`d` attacks build a lattice from shift polynomials `x^i y^j f^k e^(m-k)` and let LLL
recover the private exponent when `d < N^delta`. The hard part is *which shifts to pick* -- that
has historically been craft, not algorithm.

This repo turns it into a pipeline you can run, test and falsify:

```
construction  family_*.py        shift families S(theta), theta = (m, t)
             |
solving       lattice / det_*    monomial scaling -> integer lattice, HH condition, closed-form det
             |
backend       backends.py        FLINT (fmpz_mat.lll) first, pure-Python fallback
             |
verification  verify.py          short vectors -> polynomials -> resultant -> factors
                                 (the ONLY accepted success signal: p*q == N)
```

Three automated quality gates keep it honest: **G1** closed-form determinant vs FLINT exact
determinant, **G2** dimension convergence, **G3** an actual factorisation.

---

## Headline results

| Result | Value |
|---|---|
| End-to-end factorisation | **1024-bit RSA, `d <= N^0.267`, 20-dim lattice, ~50 ms** |
| Ceiling of the practical family | **delta ~= 0.267** (512-bit: 0.266; 1024-bit: 0.267) |
| Is 0.2929 reachable by a sublattice? | **No** -- the shift set is a *minimal square basis* |
| Margin as a predictor | precision **1.000**, recall **0.706** (perfect sieve, useless law) |
| Information cost of 0.2929 | **25 bits** of `p + q`'s high bits, *without* any trimming |

Boundary is **soft**, not sharp: `delta <= 0.245` succeeds for every seed, `0.245-0.250` is
probabilistic, `delta >= 0.250` fails for every seed.

---

## Quick start

```bash
pip install python-flint sympy gmpy2 numpy
python scripts/check_env.py            # environment probe (LLL + resultant micro-benchmarks)
python -m unittest discover -s tests   # 441 tests
```

Factor a 1024-bit modulus with `d ~ N^0.265`:

```bash
python repro/e2_bd.py --family bd_sublattice --bits 1024 --delta 0.265 --m 4 --t 1
# {"family": "bd_sublattice", "m": 4, "t": 1, "bits": 1024, "delta": 0.265,
#  "dim": 20, "margin": -48.356, "reduce_seconds": 0.0497,
#  "recovered": true, "p_bits": 512, "q_bits": 512}
```

> Note the negative margin: the Howgrave-Graham condition is **sufficient, not necessary**.
> Attacks succeed well past it. This repo measures that gap instead of hiding it.

---

## What we found (including what did *not* work)

| Path to beat 0.267 | Outcome | Why |
|---|---|---|
| More `y`-shifts (`t >= 2`) | no change | additional rows add determinant, not information |
| Linearisation `u = xy - 1` | **worse** (0.163) | `U ~ X*Y` costs `delta*log2 N` bits per dimension |
| Sublattice trimming (drop rows) | impossible | kept rows still contain the dropped pivot columns -> `rows < cols` |
| `(u, x, y)` basis + restricted `k` | not a basis for `t >= 1` | `y`-rows spill into the mixed family `u^c x^a y^j` |
| Column elimination | impossible | every column is linearly independent (`rank(M minus {c}) < rank(M)`) |
| ILP over shifts (0-1 program) | 'select all' optimal | the canonical family is already `rows == cols` |

**The structural result**: dropping a row cannot free a column and dropping a column cannot
preserve rank, so the shift set is a **minimal square basis** -- there is no legal sublattice.
If Boneh-Durfee's 0.2929 holds, it must come from a *different family*, not a subset of this one.

### The other half: information buys delta

Knowing the high bits of `y0 = p + q` shifts the root (`y0 = y_known + z`), leaving the polynomial
shape unchanged with a smaller bound `Z = Y/2^t`:

| known bits | 0 | 32 | 64 | 96 | 128 |
|---|---|---|---|---|---|
| measured `delta_max` | 0.2695 | 0.3080 | 0.3466 | 0.3903 | 0.4350 |

| target delta | 0.285 | **0.292** | 0.300 | 0.350 |
|---|---|---|---|---|
| bits of `p+q` needed | 20 | **25** | 32 | 70 |

So the missing 0.026 is not (only) a construction problem -- 25 bits of leakage closes it with
no sublattice at all.

---

## Layout

```
lattice_search/   26 modules: families, lattice, determinants, verification, records
  family_bd.py    canonical Boneh-Durfee family (+ published/no-e variants as negative controls)
  family_rect.py  x-shift-only baseline
  family_hm.py    Herrmann-May unravelled (implemented; NOT a lattice basis)
  family_lin.py   linearisation (negative result)
  family_trim.py  sublattice trimming (proved impossible)
  partial.py      information -> delta (known high bits of p+q)
  multivar.py     minimal k-variable Coppersmith (k <= 3)
  verify.py       short vectors -> resultant -> factors (G3)
  det_analysis.py G1: closed-form vs FLINT determinant
repro/            E1 Wiener, E2 Boneh-Durfee, E3 practical-bound runners
scripts/          environment probe, frontier scan, record rendering
tests/            441 tests (unittest, no pytest needed)
notes/            16 analyses + 15 JSONL datasets (the single source of truth)
docs/             spec, technical report, environment notes
```

Every number in this README is traceable to a row in `notes/*.jsonl`.

Code, tests and this README are in English; the analysis notes under `notes/` and `docs/`
are written in Chinese (they are lab notebook entries, kept verbatim).

Start with:

- [docs/technical-report.md](docs/技术报告-2026-12-08.md) -- the full write-up
- [notes/why-not-0292.md](notes/why-not-0292.md) -- five independent reasons the ceiling is 0.267
- [notes/information-delta.md](notes/information-delta.md) -- information buys delta
- [notes/audit-2026-12-08.md](notes/audit-2026-12-08.md) -- the silent-failure audit that changed the conclusions

---

## Reproducing the ceiling claim

```bash
python scripts/frontier.py --bits 512 --delta 0.20 0.28 --m 2 3 4 5 6 --t 0 1
python repro/e3_practical.py --sweep --bits 1024 --deltas 0.265 0.285 --m-values 4 --t 1
```

---

## Honest scope

- **Not** a general-purpose crypto tool. It attacks *artificially small* private exponents;
  real keys use full-size `d` and are unaffected.
- The 0.2929 reproduction is **not** achieved; the repo explains why, with five independent
  lines of evidence rather than a parameter tweak.
- Reported margins use the conservative LLL bound; actual success is measured separately
  because the bound is sufficient, never necessary.

---

## License

MIT -- see [LICENSE](LICENSE).