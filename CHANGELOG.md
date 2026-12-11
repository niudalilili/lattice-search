# Changelog

All notable changes to this project are recorded here.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.2.0] - 2026-12-11

Correctness-repair release. Several 0.1.0 structural claims are withdrawn; see
`docs/CLAIMS.md` for the only current status source.

### Added

- `lattice.analyze_basis`: square, rectangular full-row-rank and rank-deficient
  bases are classified separately; rectangles use exact Gram covolume.
- `model.score_basis`: HH scoring for rectangular low-rank lattices.
- `release_records.py`: schema-v2 records with commit, rows/cols/rank,
  determinant convention, full timing split and `p*q == N` receipts.
- `scripts/run_v4.py` and `scripts/release_summary.py`: fixed release protocols.
- Explicit family names `custom_all_yshift_e`, `custom_all_yshift_noe`,
  `bd_std_restricted`, `hm_xy_expanded`, `hm_legacy_1plusy`.
- `hm_unravelled.py`: formal three-variable candidate construction.

### Changed

- Single E2 runs no longer write experiment notes unless `--record` is passed.
- E2/E3 reduce the lattice once and reuse the vectors for recovery.
- Recovery statistics are per-call; the module-global stats dict was removed.
- CI installs the lock file, requires the environment probe, and validates the
  historical record schema.

### Withdrawn / corrected

- “0.267 is a supremum” is downgraded to a bounded measured observation.
- “No legal sublattice exists” is withdrawn: rectangular full-row-rank bases
  are valid lattices.
- The old HM “not a basis” result is withdrawn: the implementation used
  `T=1+y` while the documentation claimed `T=1+xy`.
- “~50 ms end-to-end” is corrected to a measured wall-time median of ~3.19 s;
  LLL itself is ~0.04 s.

### Measured in this release

- 1024-bit, `m=4,t=1,delta=0.265`: 4/4 fixed seeds recovered with `p*q == N`.
- 512-bit fixed grid: `m=5,t=1` recovered 5/5 at 0.267; `m=4,t=1` 2/5.
- 512-bit, `delta=0.2929`, `m=4,t=1`: 24 known high bits recovered 5/5.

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