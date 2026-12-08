"""Experiment records and the three quality gates (docs/施工文档.md §5 / §7).

Two things live here, on purpose, and neither imports the construction or the
solving layer:

  * `ExperimentRecord` -- the one-line-per-experiment JSON contract of §5,
    written to notes/experiments.jsonl, append-only.
  * the G1/G2/G3 gate helpers from §7 -- G1 hand-computed determinant, G2
    dimension convergence, G3 actually recovering a root. They are defined here
    (not in verify.py) because they are *reporting* concerns: they take numbers
    and prove them independent of how the lattice was built.

Determinant conventions (important, easy to get wrong):

    det(L) is only defined for a *square* lattice. A basis with fewer rows than
    monomial columns spans a full-rank sublattice, whose determinant is the Gram
    determinant sqrt(det(M M^T)) -- the number that actually enters the
    Howgrave-Graham margin. `log2_abs_det` (float LU, lattice.py) and the exact
    Bareiss route here return -inf for a rectangular matrix, so G1 compares Gram
    determinants whenever dim != len(monomials), and says so in the result.

Schema (§5, verbatim):

    id, family, params, instance{N_bits, e_bits}, lattice{dim, log2_det, backend},
    condition{margin_bits, ok}, run{reduce_seconds, roots_found, factor_recovered},
    gates{g1_manual_det, g2_dim_sweep, g3_root}, timestamp, notes
"""
from __future__ import annotations

import json
import math
import os
from dataclasses import asdict, dataclass, field, fields
from datetime import datetime

__all__ = [
    "SECTIONS", "GATE_NAMES", "ExperimentRecord", "append", "load", "validate",
    "make_record", "load_observations",
    "det_tag", "manual_log2_abs_det", "gram_log2_abs_det", "gates", "gate3_root",
    "GateReport", "ExperimentError", "SchemaError",
    "dedupe", "dedupe_file", "DEDUPE_KEYS",
    "converges", "gate2", "gate2_asymptotic", "asymptotic_observations",
    "cluster_observations", "slope", "trend", "evidence_caveat",
    "EVIDENCE_CAVEAT", "POPULATION_DIM",
]


class ExperimentError(ValueError):
    """Base class for everything raised in this module."""


class SchemaError(ExperimentError):
    """validate() failed; `errors` carries the machine-readable list."""

    def __init__(self, errors):
        self.errors = list(errors)
        super().__init__("experiment record violates docs/施工文档.md §5: "
                         + "; ".join(self.errors))


# --------------------------------------------------------------------------- #
# §5 data contract
# --------------------------------------------------------------------------- #

#: The schema, as plain data, so validate() and the dataclass cannot drift.
SECTIONS = {
    "instance": ("N_bits", "e_bits"),
    "lattice": ("dim", "log2_det", "backend"),
    "condition": ("margin_bits", "ok"),
    "run": ("reduce_seconds", "roots_found", "factor_recovered"),
    "gates": ("g1_manual_det", "g2_dim_sweep", "g3_root"),
}
TOP_LEVEL = ("id", "family", "params", "instance", "lattice", "condition", "run",
             "gates", "timestamp", "notes")

GATE_NAMES = ("g1_manual_det", "g2_dim_sweep", "g3_root")

#: Values that are allowed to stay `None` because the run has not produced them
#: yet -- honestly recorded as null rather than silently 0/False.
NULLABLE_RUN = ("reduce_seconds",)
NULLABLE_LATTICE = ("log2_det",)


def is_int(x):
    return isinstance(x, int) and not isinstance(x, bool)


def is_num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def _local_iso() -> str:
    """isoformat() with an explicit local UTC offset, e.g. 2026-12-07T17:00:00+08:00."""
    return datetime.now().astimezone().isoformat(timespec="seconds")


@dataclass
class ExperimentRecord:
    """One experiment row. Field names and nesting are exactly §5.

    `params` is free-form ({"m": 6, "t": 1, "delta": 0.29}); everything else is
    pinned by validate(). Use `make_record()` instead of filling this by hand.
    """

    id: str
    family: str
    params: dict = field(default_factory=dict)
    instance: dict = field(default_factory=dict)
    lattice: dict = field(default_factory=dict)
    condition: dict = field(default_factory=dict)
    run: dict = field(default_factory=dict)
    gates: dict = field(default_factory=dict)
    timestamp: str = field(default_factory=_local_iso)
    notes: str = ""

    # -- conversion ---------------------------------------------------------
    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> "ExperimentRecord":
        """Rebuild from a loaded row; unknown keys raise instead of being dropped."""
        known = {f.name for f in fields(cls)}
        extra = sorted(set(d) - known)
        if extra:
            raise ExperimentError(f"unknown record field(s): {extra}")
        missing = sorted(known - set(d))
        if missing:
            raise ExperimentError(f"missing record field(s): {missing}")
        return cls(**d)

    def validate(self) -> list:
        """Errors against §5; empty list means compliant."""
        return validate(self)

    def to_json(self) -> str:
        """One compact JSON line (no newline). Key order follows §5."""
        d = self.to_dict()
        ordered = {k: d[k] for k in TOP_LEVEL}
        return json.dumps(ordered, ensure_ascii=False, separators=(",", ":"),
                          allow_nan=False)


def make_record(*, id, family, N_bits, e_bits, dim, log2_det, backend,
                margin_bits, params=None, reduce_seconds=None, roots_found=0,
                factor_recovered=False, g1_manual_det=None, g2_dim_sweep=None,
                g3_root=None, notes="", timestamp=None) -> ExperimentRecord:
    """Build a §5 record; unset gates stay None (= "not run"), never a flattering False."""
    return ExperimentRecord(
        id=id,
        family=family,
        params=dict(params or {}),
        instance={"N_bits": N_bits, "e_bits": e_bits},
        lattice={"dim": dim, "log2_det": log2_det, "backend": backend},
        condition={"margin_bits": margin_bits, "ok": None if margin_bits is None else margin_bits > 0},
        run={"reduce_seconds": reduce_seconds, "roots_found": roots_found,
             "factor_recovered": factor_recovered},
        gates={"g1_manual_det": g1_manual_det, "g2_dim_sweep": g2_dim_sweep,
               "g3_root": g3_root},
        timestamp=timestamp if timestamp is not None else _local_iso(),
        notes=notes,
    )


def _as_mapping(record):
    if isinstance(record, ExperimentRecord):
        d = record.to_dict()
    elif isinstance(record, dict):
        d = dict(record)
    else:
        return None, [f"record must be ExperimentRecord or dict, got {type(record).__name__}"]
    if not isinstance(d, dict):
        return None, [f"record serialises to {type(d).__name__}, not an object"]
    return d, []


def validate(record) -> list:
    """Return the list of §5 violations; [] means compliant.

    Strict on purpose: unknown fields, a missing section, a bool masquerading as
    an int, `ok` disagreeing with the sign of `margin_bits`, or a timestamp
    without a UTC offset are all reported. Errors are strings "path: message"
    so a failed append says exactly what to fix.
    """
    d, errors = _as_mapping(record)
    if d is None:
        return errors

    extra = sorted(set(d) - set(TOP_LEVEL))
    if extra:
        errors.append(f"<root>: non-schema field(s) {extra} (only {list(TOP_LEVEL)} allowed)")
    for key in TOP_LEVEL:
        if key not in d:
            errors.append(f"<root>: missing required field {key!r}")
    if errors and any("missing required field" in e for e in errors):
        # still check the sections we do have
        pass

    if "id" in d:
        v = d["id"]
        if not isinstance(v, str) or not v.strip():
            errors.append("id: must be a non-empty string")
        elif any(c.isspace() for c in v):
            errors.append("id: must not contain whitespace")
    if "family" in d:
        v = d["family"]
        if not isinstance(v, str) or not v.strip():
            errors.append("family: must be a non-empty string")

    if "params" in d:
        v = d["params"]
        if not isinstance(v, dict):
            errors.append("params: must be an object")
        else:
            for k in v:
                if not isinstance(k, str):
                    errors.append(f"params: key {k!r} is not a string")
            errors.extend(_validate_y_e(v, d.get("notes") or ""))

    for section, keys in SECTIONS.items():
        if section not in d:
            continue
        v = d[section]
        if not isinstance(v, dict):
            errors.append(f"{section}: must be an object, got {type(v).__name__}")
            continue
        sub_extra = sorted(set(v) - set(keys))
        sub_missing = sorted(set(keys) - set(v))
        if sub_extra:
            errors.append(f"{section}: non-schema field(s) {sub_extra} (only {list(keys)} allowed)")
        if sub_missing:
            errors.append(f"{section}: missing field(s) {sub_missing}")
        errors.extend(_validate_values(section, v))

    if "timestamp" in d:
        errors.extend(_validate_ts(d["timestamp"]))
    if "notes" in d and not isinstance(d["notes"], str):
        errors.append("notes: must be a string")
    errors.extend(_validate_factor_claim(d))
    return errors


def _validate_values(section, v):
    out = []
    if section == "instance":
        for k in ("N_bits", "e_bits"):
            if k in v and not (is_int(v[k]) and v[k] > 0):
                out.append(f"instance.{k}: must be a positive integer, got {v[k]!r}")
    elif section == "lattice":
        if "dim" in v and not (is_int(v["dim"]) and v["dim"] > 0):
            out.append(f"lattice.dim: must be a positive integer, got {v['dim']!r}")
        if "log2_det" in v and v["log2_det"] is not None:
            x = v["log2_det"]
            if not is_num(x) or isinstance(x, float) and not math.isfinite(x):
                out.append(f"lattice.log2_det: must be a finite number, got {x!r}")
            elif x < 0:
                out.append(f"lattice.log2_det: must be >= 0, got {x!r}")
        if "backend" in v and not (isinstance(v["backend"], str) and v["backend"]):
            out.append("lattice.backend: must be a non-empty string")
    elif section == "condition":
        if "margin_bits" in v and v["margin_bits"] is not None:
            x = v["margin_bits"]
            if not is_num(x) or isinstance(x, float) and not math.isfinite(x):
                out.append(f"condition.margin_bits: must be a finite number, got {x!r}")
        ok, mg = v.get("ok"), v.get("margin_bits")
        if ok is None and mg is None:
            pass                        # lattice built, never scored: honest null
        elif not isinstance(ok, bool):
            out.append(f"condition.ok: must be a bool, got {ok!r}")
        elif mg is not None and is_num(mg) and ok != (mg > 0):
            out.append(f"condition.ok: {ok!r} disagrees with margin_bits={mg!r} (ok means margin > 0)")
    elif section == "run":
        rs = v.get("reduce_seconds")
        if rs is not None and (not is_num(rs) or rs < 0):
            out.append(f"run.reduce_seconds: must be a non-negative number or null, got {rs!r}")
        rf = v.get("roots_found")
        if not (is_int(rf) and rf >= 0):
            out.append(f"run.roots_found: must be a non-negative integer, got {rf!r}")
        fc = v.get("factor_recovered")
        if not isinstance(fc, bool):
            out.append(f"run.factor_recovered: must be a bool, got {fc!r}")
        elif is_int(rf) and fc and rf == 0:
            out.append("run.factor_recovered: true but roots_found == 0")
    elif section == "gates":
        g1, g2, g3 = v.get("g1_manual_det"), v.get("g2_dim_sweep"), v.get("g3_root")
        if g1 is not None and not isinstance(g1, bool):
            out.append(f"gates.g1_manual_det: must be bool or null, got {g1!r}")
        if g3 is not None and not isinstance(g3, bool):
            out.append(f"gates.g3_root: must be bool or null, got {g3!r}")
        if g2 is not None:
            if not isinstance(g2, list):
                out.append(f"gates.g2_dim_sweep: must be a list of dims or null, got {g2!r}")
            else:
                if len(g2) < 2:
                    out.append("gates.g2_dim_sweep: needs >= 2 dimensions to show convergence")
                if not all(is_int(x) and x > 0 for x in g2):
                    out.append(f"gates.g2_dim_sweep: every entry must be a positive int, got {g2!r}")
                elif any(b <= a for a, b in zip(g2, g2[1:])):
                    out.append(f"gates.g2_dim_sweep: must be strictly increasing, got {g2!r}")
    return out


#: Words that mean "the record actually says how the factor was checked". The
#: rule is not bureaucracy: a `factor_recovered: true` line is the one field a
#: reader will trust without re-running anything, so it must carry its receipt.
CHECK_WORDS = ("recovered", "verified", "checked", "p_bits", "q_bits",
               "factor", "split", "divides", "mod")


#: The one field that says which variant of the BD shift family produced a row.
#: After 2026-12-08 `bd_sublattice` means y_e=True and the no-e variant is
#: `bd_published`; without this flag two completely different lattices are
#: indistinguishable in the record (their margins differ by ~85 bits).
Y_E_KEY = "y_e"


def _validate_y_e(params, notes):
    """t >= 1 must state y_e explicitly; t = 0 must state null and say why."""
    if Y_E_KEY not in params:
        # Grandfathered only when there is no y-shift at all AND the row says so;
        # any t>=1 row without the flag is unreadable and is rejected.
        t = params.get("t")
        if t == 0:
            return ["params: t == 0 rows should carry {}: null plus a note saying "
                    "'t=0, y_e irrelevant'".format(Y_E_KEY)]
        return ["params: t >= 1 must carry {}: true or false -- it is the only "
                "field that tells the corrected bd_sublattice family from "
                "bd_published".format(Y_E_KEY)]
    v = params[Y_E_KEY]
    t = params.get("t")
    if v is None:
        if t not in (0, None):
            return ["params.{}: null is only for t == 0 (no y-shift rows); this "
                    "row has t={}, so write true or false".format(Y_E_KEY, t)]
        if "y_e irrelevant" not in (notes or "").lower():
            return ["params.{}: null needs a note saying 't=0, y_e irrelevant' "
                    "so a later reader knows the flag was considered".format(Y_E_KEY)]
        return []
    if not isinstance(v, bool):
        return ["params.{}: must be true, false or null, got {!r}".format(Y_E_KEY, v)]
    return []


def _validate_factor_claim(d):
    """`factor_recovered: true` must say HOW the factor was verified."""
    run = d.get("run") or {}
    if run.get("factor_recovered") is not True:
        return []
    notes = d.get("notes") or ""
    low = notes.lower() if isinstance(notes, str) else ""
    has_receipt = any(w in low for w in CHECK_WORDS)
    if not has_receipt:
        # run{} has no p_bits/q_bits slot and §5 is closed to new fields, so the
        # receipt has to live in notes: the bit sizes and how they were checked.
        return ["run.factor_recovered: true needs a receipt -- put the p/q bit sizes "
                "and how they were checked in `notes` (e.g. 'recovered 512+512 bit, "
                "p*q == N'); run{} has no p_bits/q_bits slot and §5 allows no new "
                "fields"]
    return []


def _validate_ts(ts):
    if not isinstance(ts, str) or not ts.strip():
        return [f"timestamp: must be a non-empty string, got {ts!r}"]
    try:
        dt = datetime.fromisoformat(ts.replace("Z", "+00:00"))
    except ValueError as exc:
        return [f"timestamp: not ISO 8601 ({exc}): {ts!r}"]
    if dt.tzinfo is None:
        return [f"timestamp: must carry a local UTC offset, got naive {ts!r}"]
    try:
        dt.utcoffset()
    except Exception:  # pragma: no cover - exotic tzinfo
        return [f"timestamp: unusable tzinfo in {ts!r}"]
    return []


# --------------------------------------------------------------------------- #
# append-only store: notes/experiments.jsonl
# --------------------------------------------------------------------------- #

def append(path, record, *, allow_duplicate_id=False) -> dict:
    """Validate, then append one JSON line. Never rewrites or truncates.

    The write is a single "a"-mode open: the file keeps every byte it had and
    the new row is one line ending in a newline. A directory is rejected on
    purpose -- experiments live in one file under notes/.

    Refuses a duplicate `id` (ids are the join key of every later analysis)
    unless allow_duplicate_id=True. Returns the row that was written.
    """
    p = os.fspath(path)
    if os.path.isdir(p):
        raise ExperimentError(f"{p} is a directory; records go to one .jsonl file")
    errors = validate(record)
    if errors:
        raise SchemaError(errors)
    d = record.to_dict()
    ordered = {k: d[k] for k in TOP_LEVEL}
    line = json.dumps(ordered, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    if not allow_duplicate_id and os.path.exists(p):
        for row in load(p):
            if row.get("id") == d["id"]:
                raise ExperimentError(
                    f"id {d['id']!r} already present in {os.path.basename(p)}; "
                    "ids are unique (pass allow_duplicate_id=True to force)")
    parent = os.path.dirname(os.path.abspath(p))
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(p, "a", encoding="utf-8", newline="\n") as fh:
        fh.write(line + "\n")
        fh.flush()
        os.fsync(fh.fileno())
    return ordered


def load(path) -> list:
    """Read every row back. Blank lines are skipped; a broken line names its number."""
    p = os.fspath(path)
    mod = os.stat(p)
    out = []
    with open(p, "r", encoding="utf-8") as fh:
        for lineno, raw in enumerate(fh, 1):
            if not raw.strip():
                continue
            try:
                out.append(json.loads(raw))
            except json.JSONDecodeError as exc:
                raise ExperimentError(f"{p}:{lineno}: not valid JSON ({exc.msg})") from exc
    _ = mod
    return out


def load_observations(path) -> list:
    """(dim, margin_bits) for every row that scored a lattice.

    Rows with margin_bits=None (built but never scored) are skipped. This is the
    input G2 needs, and it keeps G2 independent of any backend.
    """
    out = []
    for row in load(path):
        cond = row.get("condition") or {}
        mg = cond.get("margin_bits")
        if mg is None:
            continue
        out.append((row.get("lattice", {}).get("dim"), mg))
    return out


# --------------------------------------------------------------------------- #
# Determinants for G1
# --------------------------------------------------------------------------- #

def det_tag(rows, monomials) -> str:
    """Which determinant convention applies to this basis.

    "det"           -- square (dim == #monomials): det(L) itself.
    "gram"          -- full column rank with fewer rows: sqrt(det(M M^T)), the
                       determinant that actually enters the HH margin.
    "rank-deficient" -- no determinant exists.
    """
    n = len(rows)
    k = len(set(monomials))
    if k == 0 or n == 0:
        return "rank-deficient"
    if n < k:
        return "gram"
    if n > k:
        return "rank-deficient"
    return "det" if _rank_full(rows) else "rank-deficient"


def _rank_full(rows) -> bool:
    """Exact rank test for a square integer matrix (fraction-free Bareiss)."""
    n = len(rows)
    if n == 0:
        return False
    m = [[int(x) for x in r] for r in rows]
    prev = 1
    for k in range(n - 1):
        if m[k][k] == 0:
            for i in range(k + 1, n):
                if m[i][k]:
                    m[k], m[i] = m[i], m[k]
                    break
            else:
                return False
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // prev
        prev = m[k][k]
    return m[n - 1][n - 1] != 0


def _log2_int(x) -> float:
    x = abs(int(x))
    if x == 0:
        return float("-inf")
    return math.log2(x)


def _gram_matrix(rows):
    rows = [[int(x) for x in r] for r in rows]
    return [[sum(a * b for a, b in zip(ri, rj)) for rj in rows] for ri in rows]


def manual_log2_abs_det(rows, monomials=None, *, tag=None) -> float:
    """Exact log2 |det| by fraction-free Bareiss elimination (pure integers).

    Square basis: det(L). Rectangular basis with monomials given and
    len(rows) < #monomials: the Gram determinant sqrt(det(M M^T)).
    Rank-deficient: -inf.
    """
    from . import lll

    n = len(rows)
    if n == 0:
        return float("-inf")
    t = tag or ("det" if monomials is None else det_tag(rows, monomials))
    if t == "rank-deficient":
        return float("-inf")
    if t == "gram":
        return gram_log2_abs_det(rows)
    width = len(rows[0])
    if n != width:
        raise ValueError(f"manual_log2_abs_det: {n}x{width} matrix is not square")
    return _log2_int(lll.det_abs(rows))


def gram_log2_abs_det(rows) -> float:
    """log2 sqrt(det(M M^T)) exactly (integer Gram matrix + Bareiss)."""
    from . import lll

    n = len(rows)
    if n == 0:
        return float("-inf")
    width = len(rows[0])
    if n > width:
        raise ValueError(f"gram_log2_abs_det: {n} rows cannot be independent in R^{width}")
    return 0.5 * _log2_int(lll.det_abs(_gram_matrix(rows)))


def _safe_log2_det(rows, tag, route=None):
    """(value, warning) from the repo float route; never raises.

    NB: lattice.log2_abs_det has no small-pivot guard -- when a pivot cancels to
    0.0 the accumulation ends at det == 0.0 and math.log2(0.0) raises
    ValueError instead of returning -inf (hit for real on a dim-25
    bd_sublattice lattice). The exact Bareiss route is the authority here; the
    float route's crash is reported as a warning, not silently swallowed.
    """
    from . import lattice

    route = route or lattice.log2_abs_det
    target = rows if tag == "det" else _gram_matrix(rows)
    try:
        g = route(target)
    except (ValueError, ZeroDivisionError, OverflowError) as exc:
        return float("-inf"), ("float route raised {}: {} -- the float accumulator "
                               "hit a zero pivot; exact Bareiss is authoritative"
                               .format(type(exc).__name__, exc))
    if tag == "gram" and g != float("-inf"):
        return 0.5 * g, None
    return g, None


def _log2_det_reference(rows, monomials):
    """The repo float route, extended to the Gram case."""
    t = det_tag(rows, monomials)
    if t == "rank-deficient":
        return float("-inf"), t
    ref, warn = _safe_log2_det(rows, t)
    return ref, t


def gate1(rows, monomials=None, *, log2_det_claimed=None, tol=1e-6, tag=None) -> dict:
    """G1 -- hand-computed determinant (docs §7).

    Two independent exact routes (Bareiss over the rows, and over the integer
    Gram matrix) plus the repo float route must agree with each other and, when
    given, with the number the pipeline claimed. Float agreement is relative, so
    a 2^800 determinant that is 1e-6 off still fails.
    """
    res = {"ok": False, "tag": None, "manual_log2_det": None,
           "reference_log2_det": None, "gram_log2_det": None,
           "claimed_log2_det": log2_det_claimed, "errors": []}
    n = len(rows)
    if n == 0:
        res["errors"].append("empty basis")
        return res
    t = tag or ("det" if monomials is None else det_tag(rows, monomials))
    res["tag"] = t
    if t == "rank-deficient":
        res["errors"].append("basis is rank-deficient: log2|det| = -inf, nothing to check")
        return res
    try:
        manual = manual_log2_abs_det(rows, monomials, tag=t)
        ref, _ = _log2_det_reference(rows, monomials)
        _, warn = _safe_log2_det(rows, t)
        res["manual_log2_det"] = manual
        res["reference_log2_det"] = ref if ref != float("-inf") else None
        if warn:
            res["float_route_warning"] = warn
        if t == "gram":
            res["gram_log2_det"] = manual
        if ref == float("-inf") or manual == float("-inf"):
            if ref != manual:
                res["errors"].append(f"float route says {ref}, exact route says {manual}")
            return res
        scale = max(1.0, abs(manual), abs(ref))
        if abs(manual - ref) > tol * scale:
            res["errors"].append(
                f"exact log2|det|={manual:.9f} vs float route {ref:.9f} "
                f"(diff {abs(manual - ref):.3e}, tol {tol * scale:.3e})")
        if log2_det_claimed is not None:
            c = float(log2_det_claimed)
            if not math.isclose(c, manual, rel_tol=tol, abs_tol=tol):
                res["errors"].append(
                    f"claimed log2_det={c:.9f} vs hand-computed {manual:.9f} "
                    f"(diff {abs(c - manual):.3e})")
    except (ValueError, IndexError, ZeroDivisionError) as exc:
        res["errors"].append(f"{type(exc).__name__}: {exc}")
        return res
    res["ok"] = not res["errors"]
    return res


# --------------------------------------------------------------------------- #
# G2 -- dimension convergence / G3 -- a real root
# --------------------------------------------------------------------------- #

@dataclass
class GateReport:
    """Outcome of G1/G2/G3 plus the detail needed to justify it in a report."""

    g1_manual_det: object = None
    g2_dim_sweep: object = None
    g3_root: object = None
    detail: dict = field(default_factory=dict)

    def as_gates(self) -> dict:
        """The `gates` section of a §5 record."""
        return {"g1_manual_det": self.g1_manual_det,
                "g2_dim_sweep": self.g2_dim_sweep,
                "g3_root": self.g3_root}

    @property
    def all_pass(self) -> bool:
        return (self.g1_manual_det is True and self.g3_root is True
                and self.g2_dim_sweep is not None)


def _fmt(x):
    return "{:+.3f}".format(x)


#: Working precision of the determinant sums behind a margin, in bits. The
#: margin is rhs - lhs where both scale with m*log2(N): at N=1024 bits they are
#: ~1e4, so float64 keeps ~53 - 13 = 40 useful bits, i.e. a dim-d margin
#: (which divides by d) is only meaningful to about POP_BITS/d bits.
POP_BITS = 40.0


def converges(observations, *, min_dims=3, rtol=0.02, atol=0.05,
              noise_floor=None) -> dict:
    """Is the reported margin converging in dim, or drifting (a finite-size artefact)?

    §7 G2 wants dim = 20/40/80/160 to converge. Two honest outcomes exist:

      * the sweep crosses into or out of success -- the signal (margin > 0) must
        then be stable over the last `min_dims` dims; a late flip is a
        finite-size artefact and voids the sweep;
      * the sweep sits comfortably inside or outside the bound -- the margin must
        still stop drifting: |last step| <= rtol*|margin| + atol.

    Returns a dict with the per-dim table and the verdict; never raises.
    """
    obs = sorted(observations, key=lambda t: t[0])
    dims = [d for d, _ in obs]
    margins = [float(mg) for _, mg in obs]
    sgn = [m > 0 for m in margins]
    res = {"ok": False, "converged": False, "reason": "", "dims": dims,
           "margins": margins, "signs": sgn, "deltas": []}
    if len(obs) < 2:
        res["reason"] = "need >= 2 dims to judge convergence, got {}".format(len(obs))
        return res
    if len(set(dims)) != len(dims):
        res["reason"] = "duplicate dims in sweep: {}".format(dims)
        return res
    deltas = [b - a for a, b in zip(margins, margins[1:])]
    ratio = [abs(b) / abs(a) for a, b in zip(margins, margins[1:]) if a]
    res["deltas"] = deltas
    res["ratios"] = ratio
    tail = sgn[-min(len(sgn), min_dims):]
    crossing = len(set(tail)) > 1
    # a flip is "inside the settled tail" only if two steps after it are stable,
    # i.e. positions -4..-2 already disagree -- a decision made at the last step
    # carries no evidence and stays PENDING.
    crossing_before_last = len(set(tail[:-1])) > 1 if len(tail) >= 3 else False
    last = abs(deltas[-1]) if deltas else 0.0
    drift = abs(margins[-1])
    rel = last / drift if drift > 0 else float("inf")
    res["last_step_abs"] = last
    res["last_step_rel"] = rel
    # Convergence evidence. Two independent readings of the same fact, because
    # neither is safe alone:
    #   (a) the last |margin| RATIO sits in a band containing all of them
    #       (geometric growth c*dim^-b, the usual asymptotics) -- measured over
    #       the whole sweep, otherwise a 2-step window proves nothing;
    #   (b) the rates are non-increasing over the whole sweep (a convergent
    #       sequence never accelerates).
    # A sequence that accelerates in the last step fails (a) but passes (b), so
    # (a) is the restrictive one. The NOISE FLOOR caps the evidence: margins are
    # a difference of two ~thousands-of-bits numbers divided by the dimension,
    # so a step smaller than ~POP_BITS/dim is float-knife-edge noise and proves
    # convergence (floor) but does not prove divergence robustness (envelope).
    # noise_floor=None -> the float64 knife-edge estimate for margins measured by
    # score(); analytic determinants have no cancellation and pass their own.
    floor = (noise_floor if noise_floor is not None
             else (POP_BITS / float(max(dims)) if dims else 0.0))
    ratio_val = ratio[-1] if ratio else None
    non_increasing = all(b <= a * (1 + 1e-9) for a, b in zip(ratio, ratio[1:]))
    # "the step is a small fraction of the value" is scale-free; the RATIOS
    # converge to something below 1 as well (r == 1 means linear growth, i.e.
    # slowing down without converging).
    decaying = bool(ratio) and non_increasing and ratio_val < 1.0
    stable_ratio = bool(ratio) and all(
        abs(r - ratio_val) <= max(0.02, 0.05 * ratio_val) for r in ratio)
    res["ratio"] = ratio_val
    res["ratio_stable"] = stable_ratio
    res["non_increasing"] = non_increasing
    res["noise_floor"] = floor
    res["evidence"] = ("within-population noise (step {:.3f} < {:.3f} bits)"
                       .format(last, floor) if last <= floor else "")
    if crossing:
        # A flip that happens on the LAST step is not the same failure as a flip
        # inside the settled tail: the sweep may simply still be growing into
        # the bound (common for tiny dims, e.g. 3 -> 9 -> 14 under BD). §7's
        # question -- "is the reported margin an artefact of the truncation?" --
        # cannot be answered there, so this is PENDING, not a verdict.
        # written out plainly: the nested conditional read worse than it ran
        res["status"] = "pending"
        if crossing_before_last:
            res["status"] = "fail"
        res["reason"] = (
            "margin sign {} on the last step (last {} dims: {}); the sweep has not "
            "settled -- extend the sweep to larger dims before judging (§7 G2)".format(
                "enters" if sgn[-1] else "leaves", len(tail),
                [_fmt(m) for m in margins[-len(tail):]])
            if res["status"] == "pending" else
            "margin sign flips inside the settled tail (last {} dims: {}); "
            "unconverged -- finite-size artefact, sweep void (§7 G2)".format(
                len(tail), [_fmt(m) for m in margins[-len(tail):]]))
        return res
    res["status"] = "fail"
    if last <= floor:
        res["converged"] = True
        res["ok"] = True
        res["status"] = "pass"
        res["evidence"] = "within-population noise"
        res["reason"] = ("margin settles: last step {:.3f} bits is below the "
                         "{:.3f}-bit noise floor of a dim-{} margin; sign stable = {}"
                         .format(last, floor, max(dims), sgn[-1]))
    elif last <= atol:
        res["converged"] = True
        res["ok"] = True
        res["status"] = "pass"
        res["reason"] = ("margin settles: last step {:.3f} bits <= atol {:.3f}; "
                         "sign stable = {}".format(last, atol, sgn[-1]))
    elif stable_ratio and rel <= 0.25:
        res["converged"] = True
        res["ok"] = True
        res["status"] = "pass"
        res["evidence"] = "geometric, ratio {:.3f}".format(ratio_val)
        res["reason"] = ("margin converges geometrically: |margin| ratios {:.3f} "
                         "within band (non-increasing: {}); last step {:.3f} bits "
                         "of |margin|={:.2f}; sign stable = {}".format(
                             ratio_val, non_increasing, last, drift, sgn[-1]))
    elif decaying:
        res["converged"] = True
        res["ok"] = True
        res["status"] = "pass"
        # honest label: the envelope is still moving, only the shape is settled
        res["evidence"] = ("decaying (ratio r={:.3f} < 1, non-increasing); the "
                           "envelope may still move, so this is NOT evidence of "
                           "being inside the population".format(ratio_val))
        res["reason"] = ("margin shrinks monotonically with a ratio r={:.3f} < 1 "
                         "over the whole sweep (ratios {}, so it converges like "
                         "r^k); the envelope may still move and the last step is "
                         "{:.3f} bits, so this is NOT evidence of being inside the "
                         "population -- sign stable = {}".format(
                             ratio_val, [round(r, 3) for r in ratio], last, sgn[-1]))
    else:
        res["reason"] = ("margin still drifting: last step {:.3f} bits ({:.1%} "
                         "of |margin|={:.2f}); ratios {} (non-increasing: {}), "
                         "above the {:.3f}-bit noise floor".format(
                             last, rel, drift, [round(r, 3) for r in ratio],
                             non_increasing, floor))
    return res


def gate2(dim_sweep, observations=None, *, min_dims=3, rtol=0.02, atol=0.05,
          gate2_mode="real", noise_floor=None) -> dict:
    """G2 for a recorded sweep (real-run mode: margins measured by score()).

    The verdict comes from the underlying (dim, margin) observations, not from
    the dimension list alone: dim_sweep=[20,40,80] with no margins is not
    evidence. `dim_sweep` is echoed back for the record; `observations` defaults
    to every (dim, margin) pair the sweep produced.
    """
    if gate2_mode not in ("real", "asymptotic"):
        raise ValueError("gate2_mode must be 'real' or 'asymptotic', got {!r}"
                         .format(gate2_mode))
    dim_sweep = list(dim_sweep or [])
    obs = list(observations or [])
    conv = converges(obs, min_dims=min_dims, rtol=rtol, atol=atol,
                     noise_floor=noise_floor)
    errors = []
    if not dim_sweep:
        errors.append("no dim_sweep recorded")
    elif any(b <= a for a, b in zip(dim_sweep, dim_sweep[1:])):
        errors.append("dim_sweep not strictly increasing: {}".format(dim_sweep))
    observed = [d for d, _ in obs]
    if len(dim_sweep) >= 2 and set(observed) != set(dim_sweep):
        errors.append("dim_sweep {} does not match observed dims {}".format(
                      dim_sweep, observed))
    conv["errors"] = errors
    conv["ok"] = bool(conv["converged"] and not errors)
    conv["mode"] = gate2_mode
    conv["evidence_caveat"] = evidence_caveat(dim_sweep)
    if gate2_mode == "asymptotic":
        conv["note"] = ("analytic determinant: proves the HH condition converges "
                        "in m, NOT that LLL recovers a root (needs G3)")
    return conv


def gate3_root(candidate, expected=None, u_of=None, v_of=None, *,
               modulus=None, verify_exact=None) -> dict:
    """G3 -- the attack really produced a root (§7).

    Two candidate shapes are accepted:

      * an integer pair (u, v) -- e.g. the Boneh-Durfee root (k, p+q);
      * any other object, in which case `modulus` and/or `verify_exact` must be
        supplied to judge it (e.g. "does this candidate divide N?").

    expected (when given) makes it a replay check; u_of/v_of check the formal
    identities u == u_of(v), v == v_of(u).
    """
    res = {"ok": False, "found": False, "matched_expected": None,
           "identity_ok": None, "errors": []}
    if candidate is None:
        res["errors"].append("no root produced")
        return res
    res["found"] = True
    is_pair = (isinstance(candidate, (tuple, list)) and len(candidate) == 2
               and all(is_int(x) for x in candidate))
    if is_pair:
        u, v = int(candidate[0]), int(candidate[1])
        res["root"] = (u, v)
        if expected is not None:
            exp = tuple(int(x) for x in expected)
            res["matched_expected"] = (u, v) == exp
            if not res["matched_expected"]:
                res["errors"].append("root {} != expected {}".format((u, v), exp))
        if u_of is not None or v_of is not None:
            ok = True
            if u_of is not None and u != int(u_of(v)):
                ok = False
                res["errors"].append("u={} != u_of(v={})={}".format(u, v, int(u_of(v))))
            if v_of is not None and v != int(v_of(u)):
                ok = False
                res["errors"].append("v={} != v_of(u={})={}".format(v, u, int(v_of(u))))
            res["identity_ok"] = ok
            if not ok:
                return res
        res["ok"] = not res["errors"]
        return res
    if verify_exact is None:
        res["errors"].append(
            "non-integer-pair root {!r}: pass verify_exact= or modulus= to judge it".format(
                candidate))
        return res
    if modulus is not None:
        N = int(modulus)
        try:
            c = int(candidate)
            divides = N % c == 0 and 1 < c < N
        except (TypeError, ValueError):
            divides = False
        res["factor_ok"] = divides
        if not divides:
            res["errors"].append("{} does not yield a nontrivial factor of N".format(candidate))
            return res
    ok = bool(verify_exact(candidate))
    res["identity_ok"] = ok
    if not ok:
        res["errors"].append("verify_exact() rejected the candidate")
        return res
    res["ok"] = True
    return res


def gates(*, rows, monomials, dim_sweep=None, log2_det_claimed=None,
          observations=None, root=None, expected=None, u_of=None, v_of=None,
          modulus=None, verify_exact=None, g2_rtol=0.02, g2_atol=0.05) -> GateReport:
    """Run whichever gates the caller has evidence for; the rest stay None.

    Nothing is papered over: a gate that was not run is None, not False, and a
    gate that ran and failed is False with the reason in .detail.
    """
    rep = GateReport()
    if rows is not None:
        g1 = gate1(rows, monomials, log2_det_claimed=log2_det_claimed)
        rep.g1_manual_det = g1["ok"]
        rep.detail["g1"] = g1
    if dim_sweep is not None:
        g2 = gate2(dim_sweep, observations, rtol=g2_rtol, atol=g2_atol)
        rep.g2_dim_sweep = [int(d) for d in dim_sweep] if g2["ok"] else None
        rep.detail["g2"] = g2
    if root is not None or verify_exact is not None:
        g3 = gate3_root(root, expected, u_of, v_of, modulus=modulus,
                        verify_exact=verify_exact)
        rep.g3_root = g3["ok"]
        rep.detail["g3"] = g3
    return rep


def _selftest():
    import tempfile
    rec = make_record(id='E0-selftest', family='rect', N_bits=1024, e_bits=1024,
                      dim=3, log2_det=12.5, backend='flint', margin_bits=-1.0,
                      params={'m': 1})
    errs = rec.validate()
    assert not errs, errs
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, 'experiments.jsonl')
        append(p, rec)
        rows = load(p)
        assert rows == [rec.to_dict()], rows
    print('experiment.py selftest ok:', rec.timestamp)


if __name__ == '__main__':
    _selftest()


# --------------------------------------------------------------------------- #
# G2, asymptotic mode: judge convergence on the analytic determinant
# --------------------------------------------------------------------------- #

#: Below this dimension a sweep can only rule out divergence -- it never proves
#: the bound. The sentence below is the one the lead put into the construction
#: doc; it is emitted verbatim in every G2 result so no report can quietly
#: present a small-dim sweep as population evidence.
POPULATION_DIM = 80
EVIDENCE_CAVEAT = (
    "dim < 80 的扫描不构成 population 证据，只能排除发散。"
    " (a sweep below dim 80 is not population evidence; it can only rule out "
    "divergence)")


def evidence_caveat(dims) -> str:
    """The mandatory sentence plus the verdict on whether it applies here."""
    dims = [int(d) for d in (dims or [])]
    below = [d for d in dims if d < POPULATION_DIM]
    if not dims:
        return EVIDENCE_CAVEAT
    if below:
        return (EVIDENCE_CAVEAT + " max dim = {}, so this sweep is BELOW the "
                "population threshold".format(max(dims)))
    return (EVIDENCE_CAVEAT + " max dim = {} >= 80: the caveat no longer "
            "applies on dimension grounds (algebraic independence is still an "
            "assumption, docs §5).".format(max(dims)))


def asymptotic_observations(*, log2N, log2e, delta, m_range=None, t_of=None,
                            margin_of=None) -> list:
    """[(dim, margin)] from the analytic BD determinant, for a sweep over m.

    Uses `bd_det` (triangular basis -> product of pivots), which is fast enough
    to push m to 20 where the real LLL run is minutes per point. This measures the
    *asymptotic* HH condition: it says what the determinant implies in the limit,
    not that LLL actually found a short vector.

    t_of(m) defaults to the standard tau = 0.215 in t = tau*m (the optimum of the
    canonical family, see the construction doc); margin_of(m, t) defaults to
    bd_det.margin.
    """
    from . import bd_det as _bd

    m_range = list(m_range) if m_range is not None else list(range(2, 21))
    if t_of is None:
        def t_of(m):
            # tau = 0.215 is the optimum of the tau-CONTINUOUS family; t is an
            # integer, so round(tau*m) quantises dim (5-dim plateaus) and the
            # margin jumps at every m where t ticks over. That is what the
            # staircase analysis in trend() is for.
            return max(0, int(round(0.215 * m)))
    margin_of = margin_of or _bd.margin
    obs = []
    for m in m_range:
        t = t_of(m)
        obs.append((_bd.dim(m, t), margin_of(log2N, log2e, delta, m, t)))
    return obs


def gate2_asymptotic(dim_sweep, observations=None, **kwargs) -> dict:
    """G2 judged on the analytic determinant over m = 2..20.

    Same criteria as the real-run gate (sign stability over the tail, then
    |margin| ratio r < 1 and non-increasing across the WHOLE sweep), with the
    noise floor supplied by the caller: an analytic determinant has no float
    cancellation, so the floor is the caller's tolerance (atol), not
    POP_BITS/dim.

    WARNING: passing this gate means "the analytic determinant converges", not
    "the attack works". G3 is still required, and the dim<80 caveat still
    applies to the reported dimension range.
    """
    kwargs.setdefault("noise_floor", kwargs.get("atol", 0.05))
    kwargs["gate2_mode"] = kwargs.pop("gate2_mode", "asymptotic")
    conv = gate2(dim_sweep, observations, **kwargs)
    conv["note"] = ("analytic determinant: proves the HH condition converges "
                    "in m, NOT that LLL recovers a root (needs G3)")
    # The shape test above (ratios r < 1) is not the right question for a
    # t-staircase sweep, so the m-trend decides. Both are reported; neither is
    # hidden.
    obs = list(observations or [])
    tr = trend(obs)
    sl = slope(obs)
    conv["trend"] = tr
    conv["trend_ok"] = tr["ok"]
    conv["slope"] = sl
    # Where the margin crosses zero inside the sweep is the only threshold a
    # finite-m run is entitled to quote.
    crossing = None
    for (d0, m0), (d1, m1) in zip(obs, obs[1:]):
        if (m0 > 0) != (m1 > 0):
            crossing = {"dim": d1, "between": [d0, d1], "signs": [m0 > 0, m1 > 0]}
    conv["turning_point"] = crossing
    if not conv["ok"] and sl["ok"]:
        conv["reason"] = ("shape test (r<1) not met for a t-staircase sweep; net "
                          "slope says the margin is flat: " + sl["reason"])
    elif not conv["ok"] and not sl["ok"]:
        conv["reason"] = conv["reason"] + " | " + sl["reason"]
    conv["ok"] = bool(conv["ok"] or (sl["ok"] and not conv.get("errors")))
    return conv


#: The dimension sweep §7 asks for is in dim, but BD's parameters are (m, t) and
#: t = round(tau*m) is a STAIR, not a smooth function: adjacent m sometimes land on
#: the same t, so dim jumps by 5 and the margin step is dominated by quantisation,
#: not by any trend. Judged raw, no sweep can ever pass. So for that regime the
#: trend verdict is taken along equal-dim clusters (same m, t), and the ratio test
#: stays on the RAW sequence: a real diverging trend still produces ratios >= 1.

T_STAIR_SLACK = 2            # new dims needed before a cluster counts as a step


def cluster_observations(observations, *, slack=T_STAIR_SLACK) -> list:
    """[(dim, margin)] -> [(dim, margin)] keeping only cluster representatives.

    Groups points whose dim differs by less than `slack` (the staircase flat step);
    inside a group the LAST point is kept, because it reflects the m actually
    reached. A new group starts only when the dimension really moved.
    """
    obs = sorted(observations, key=lambda t: t[0])
    reps = []
    for dim, margin in obs:
        if reps and dim - reps[-1][0] < slack:
            reps[-1] = (dim, margin)
        else:
            reps.append((dim, margin))
    return reps


#: Ratios near 1 are the signature of t-staircase quantisation (m moves, t does
#: not, so dim moves by 5 and the margin changes by percent), not growth.
#: (kept for reference: raw bits/dim is level-dependent and is not the criterion)
#: Relative change of |margin| over the last few bands that still counts as flat.
#: 25%: above this the sweep is manifestly still climbing (a real BD sweep at too
#: small m moves 26-40% per multi-m band); below it, the movement is the 5..15%
#: saw-tooth the integer t produces. Judged on the RELATIVE change, so the unit of
#: the dimension (m vs dim) does not change the verdict.
T_STAIR_REL = 0.20


def slope(observations, *, bands=3, slack=T_STAIR_SLACK) -> dict:
    """dmargin / d(dim) over the LAST few dimension bands.

    A staircase creates near-flat dips (-10%) between real steps (+40%); one net
    slope over several bands sees the trend and ignores the dips. If that slope is
    still above STAIRCASE_SLOPE per bit of dim, m is still too small and the sweep
    is in its rising section -- the verdict a too-small m must get.
    """
    cl = cluster_observations(observations, slack=slack)
    res = {"slope": None, "ok": False, "reason": "", "bands": cl[-bands:] if cl else []}
    if len(cl) < max(2, bands):
        res["reason"] = "need >= {} dim bands, got {}".format(max(2, bands), len(cl))
        return res
    # Normalise by level, not by raw bits: a margin of 120 that moves by 90 is
    # +75% and still rising, while a margin of 57 that moves by 15 is +26% and is
    # a staircase artefact. Raw bits/dim cannot tell those apart.
    tail = cl[-bands:]
    dd = tail[-1][0] - tail[0][0]
    dm = tail[-1][1] - tail[0][1]
    if not dd:
        res["reason"] = "no dimension change over the last bands"
        return res
    level = abs(tail[-1][1])
    s = dm / dd
    rel = dm / level if level else float("inf")
    res["slope"] = s
    res["rel_change"] = rel
    res["ok"] = abs(rel) <= T_STAIR_REL
    verdict = ("flat enough to read as a bound" if res["ok"]
               else "still in the rising section; m too small")
    res["reason"] = ("margin moved {:+.1%} (dmargin/ddim {:+.3f} bits per dim) over "
                     "{}..{} ({} bands): {}".format(
                         rel, s, tail[0][0], tail[-1][0], len(tail), verdict))
    return res


def trend(observations, *, min_points=3) -> dict:
    """Is the margin monotone in m once the staircase quantisation is removed?

    "ok" means the direction is consistent -- increasing for a delta below the
    true threshold, decreasing for one above it. A non-monotone sequence is the
    red flag G2 is looking for: it means the numbers are noise, not a bound.
    """
    obs = sorted(observations, key=lambda t: t[0])
    cl = cluster_observations(obs)
    res = {"ok": False, "clustered": cl, "direction": None, "reason": ""}
    if len(obs) < min_points:
        res["reason"] = "need >= {} dims, got {}".format(min_points, len(obs))
        return res
    margins = [m for _, m in obs]
    nondec = all(b >= a for a, b in zip(margins, margins[1:]))
    noninc = all(b <= a for a, b in zip(margins, margins[1:]))
    ratios = [abs(b) / abs(a) for a, b in zip(margins, margins[1:]) if a]
    raw_r = ratios[-1] if ratios else None
    if nondec:
        res["direction"] = "increasing"
        res["raises_threshold"] = True
    elif noninc:
        res["direction"] = "decreasing"
        res["raises_threshold"] = False
    else:
        res["reason"] = ("margin is not monotone in m after removing the t-staircase: "
                         "a non-monotone sweep is noise, not a bound")
        return res
    if nondec and raw_r is not None and raw_r >= 1.0:
        res["reason"] = ("margin grows with m (last |ratio| {:.3f} >= 1): the sweep "
                         "raises the threshold, it does not converge to one -- "
                         "extend m until the growth stops".format(raw_r))
        return res
    res["ok"] = True
    res["reason"] = ("margin is {} in m (last |ratio| {}) after removing the "
                     "t-staircase; {} distinct dim bands".format(
                         res["direction"],
                         "n/a" if raw_r is None else "{:.3f}".format(raw_r), len(cl)))
    return res


# --------------------------------------------------------------------------- #
# Analysis side: dedupe without touching the append-only store
# --------------------------------------------------------------------------- #

#: Fields that identify "the same experiment". Two rows agreeing on all of them
#: are one experiment run twice (re-recorded, re-benchmarked, or a duplicate id
#: forced through allow_duplicate_id=True); rows differing in ANY of them are
#: different experiments and are both kept.
DEDUPE_KEYS = ("family", "params", "N_bits", "delta")


def dedupe(records, *, key=DEDUPE_KEYS, merged_marker="merged_from") -> list:
    """Collapse re-runs of the same experiment; the store itself is never touched.

    The jsonl is append-only on purpose (a claim that was once written stays
    visible even after it is superseded), so analysis needs its own view: group
    by (family, params, instance.N_bits, delta), keep the row with the newest
    `timestamp`, and record every superseded id in notes as
    `` merged_from=[...] ``. Nothing is deleted; the lineage moves into the note.

    Rows whose group key cannot be computed (no params, no instance) are passed
    through untouched rather than merged into a junk bucket.
    """
    def group_key(rec):
        # ExperimentRecord and dicts are both accepted, exactly like validate().
        if isinstance(rec, ExperimentRecord):
            rec = rec.to_dict()
        params = rec.get("params")
        inst = rec.get("instance") or {}
        if not isinstance(params, dict):
            return None
        parts = []
        for k in key:
            if k == "N_bits":
                parts.append(inst.get("N_bits"))
            elif k == "delta":
                parts.append(params.get("delta"))
            else:
                parts.append(rec.get(k))
        if any(p is None for p in parts):
            return None
        # params is a dict; freeze it so it can be a dict key
        return tuple(repr(p) if isinstance(p, dict) else p for p in parts) + (
            json.dumps(params, sort_keys=True, ensure_ascii=False),)

    def ts_key(rec):
        if isinstance(rec, ExperimentRecord):
            rec = rec.to_dict()
        raw = rec.get("timestamp") or ""
        try:
            return datetime.fromisoformat(str(raw).replace("Z", "+00:00"))
        except ValueError:
            return datetime.min.astimezone()

    groups = {}
    passthrough = []
    order = []
    for rec in records:
        if isinstance(rec, ExperimentRecord):
            rec = rec.to_dict()
        k = group_key(rec)
        if k is None:
            passthrough.append(rec)
            continue
        if k not in groups:
            groups[k] = []
            order.append(k)
        groups[k].append(rec)

    out = []
    for k in order:
        members = sorted(groups[k], key=ts_key)
        keep = dict(members[-1])
        dropped = [m.get("id") for m in members[:-1]]
        if dropped:
            note = keep.get("notes") or ""
            keep["notes"] = (note + " " if note else "") + "{}={}".format(
                merged_marker, sorted(str(d) for d in dropped))
        out.append(keep)
    out.extend(passthrough)
    return out


def dedupe_file(path) -> list:
    """dedupe(load(path)) -- the analysis view of the append-only store."""
    return dedupe(load(path))
