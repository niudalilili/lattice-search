# Changelog

All notable changes to this project are recorded here.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2026-12-08

First public release.

### Added

- Four-layer framework: construction (shift families), solving (lattice + determinants),
  backend (FLINT / pure Python), verification (resultant factor recovery).
- Three automated quality gates: **G1** closed-form vs FLINT determinant, **G2** dimension
  convergence, **G3** an actual factorisation.
- Shift families: `rect` (x-shift baseline), `bd_sublattice` (canonical Boneh-Durfee),
  `bd_published` / `bd_plain` / `bd_dual` (controls), `family_hm` (Herrmann-May unravelled),
  `family_lin` (linearisation), `family_trim` (trimming), `family_uvec*` ((u,x,y) basis).
- `partial.py`: information to delta (known high bits of `p + q`).
- `multivar.py`: minimal k-variable Coppersmith (k <= 3).
- `ilp.py`: 0-1 shift selection.
- 441 tests, 15 JSONL datasets, 16 analysis notes.

### Results

- 1024-bit RSA factored for `d <= N^0.267` (20-dim lattice, ~50 ms).
- The practical family saturates at `delta ~= 0.267`; the boundary is soft (seed-dependent
  inside `0.245-0.250`).
- The canonical shift set is a **minimal square basis**: dropping a row cannot free a column,
  and dropping a column cannot preserve rank, so no legal sublattice exists.
- Knowing 25 bits of `p + q` reaches `delta = 0.2929` without any trimming.

### Known limitations

- The literature bound `0.2929` is **not** reproduced; see `notes/why-not-0292.md`.
- `multivar.py` has no general multivariate root extraction (two toys pass).
- Boundary measurements above `m = 5` are unmeasured (single-point cost exceeds the
  research budget).

### Fixed (research-integrity issues found while building this)

- Family name `bd_sublattice` used to point at a no-e variant, which made the margin look
  excellent while recovering nothing.
- A pairing cost bound in `recover_from_polys` silently skipped every candidate pair at
  dim >= 27, presenting 'did not run' as 'did not find'.
- A singular shift matrix could turn into `margin = +inf`; `model.score` now refuses it.