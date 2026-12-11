"""Release-grade experiment records, schema v2.

This is deliberately separate from :mod:`lattice_search.experiment`, whose
schema v1 is retained for the historical JSONL files. v2 adds the fields that
made the old records ambiguous: code commit, instance seed, matrix shape/rank,
determinant convention, full timing split, recovery route and the actual
``p*q == N`` receipt.
"""
from __future__ import annotations

import json
import os
from datetime import datetime, timezone

__all__ = [
    'SCHEMA_VERSION', 'REQUIRED', 'RecordError', 'make_record',
    'validate_record', 'append_record', 'load_records', 'check_file',
]

SCHEMA_VERSION = 2

REQUIRED = {
    'schema_version', 'id', 'code_commit', 'claim_level', 'family', 'params',
    'instance', 'lattice', 'condition', 'run', 'recovery', 'gates', 'status',
    'timestamp', 'notes',
}

VALID_LEVELS = {'L0', 'L1', 'L2', 'L3', 'L4'}
VALID_STATUS = {'success', 'expected_failure', 'failure', 'timeout',
                'implementation_error'}


class RecordError(ValueError):
    """A schema-v2 record is missing, inconsistent or duplicated."""


def make_record(*, id, family, params, instance, lattice, condition, run,
                recovery, gates, status, code_commit, claim_level='L1',
                notes='', timestamp=None):
    """Build a plain dict and validate it before returning."""
    rec = {
        'schema_version': SCHEMA_VERSION,
        'id': id,
        'code_commit': str(code_commit),
        'claim_level': claim_level,
        'family': family,
        'params': params,
        'instance': instance,
        'lattice': lattice,
        'condition': condition,
        'run': run,
        'recovery': recovery,
        'gates': gates,
        'status': status,
        'timestamp': timestamp or datetime.now(timezone.utc).isoformat(),
        'notes': notes,
    }
    errors = validate_record(rec)
    if errors:
        raise RecordError('; '.join(errors))
    return rec


def validate_record(rec):
    """Return a list of schema errors (empty when valid)."""
    if not isinstance(rec, dict):
        return ['record is not a dict']
    errors = []
    missing = sorted(REQUIRED - set(rec))
    if missing:
        errors.append('missing fields: ' + ', '.join(missing))
    if rec.get('schema_version') != SCHEMA_VERSION:
        errors.append(f'schema_version must be {SCHEMA_VERSION}')
    if not isinstance(rec.get('id'), str) or not rec.get('id'):
        errors.append('id must be a non-empty string')
    if rec.get('claim_level') not in VALID_LEVELS:
        errors.append(f'invalid claim_level {rec.get("claim_level")!r}')
    if rec.get('status') not in VALID_STATUS:
        errors.append(f'invalid status {rec.get("status")!r}')
    if not isinstance(rec.get('code_commit'), str) or not rec.get('code_commit'):
        errors.append('code_commit must be a non-empty string')
    ts = rec.get('timestamp')
    if not isinstance(ts, str) or not ts:
        errors.append('timestamp must be a non-empty string')
    else:
        try:
            dt = datetime.fromisoformat(ts.replace('Z', '+00:00'))
            if dt.tzinfo is None:
                errors.append('timestamp must carry a timezone')
        except ValueError:
            errors.append('timestamp is not ISO 8601')

    lattice = rec.get('lattice') or {}
    for key in ('rows', 'cols', 'rank'):
        if not isinstance(lattice.get(key), int):
            errors.append(f'lattice.{key} must be int')
    kind = lattice.get('kind')
    det_kind = lattice.get('det_kind')
    if kind not in ('square_full', 'rect_full_row_rank', 'rank_deficient'):
        errors.append(f'invalid lattice.kind {kind!r}')
    if det_kind not in ('det', 'gram', 'none'):
        errors.append(f'invalid lattice.det_kind {det_kind!r}')
    if kind == 'rank_deficient' and det_kind != 'none':
        errors.append('rank_deficient requires det_kind=none')

    run = rec.get('run') or {}
    for key in ('instance_seconds', 'build_seconds', 'reduce_seconds',
                'verify_seconds', 'wall_seconds'):
        v = run.get(key)
        if v is not None and (not isinstance(v, (int, float)) or v < 0):
            errors.append(f'run.{key} must be a non-negative number or null')
    if run.get('lll_calls') not in (0, 1, None):
        errors.append('run.lll_calls must be 0, 1 or null')

    recovery = rec.get('recovery') or {}
    recovered = recovery.get('recovered')
    if not isinstance(recovered, bool):
        errors.append('recovery.recovered must be bool')
    if recovered:
        if recovery.get('p_times_q_equals_N') is not True:
            errors.append('recovered=true requires p_times_q_equals_N=true')
        if not recovery.get('route'):
            errors.append('recovered=true requires a recovery route')
        if not recovery.get('p_bits') or not recovery.get('q_bits'):
            errors.append('recovered=true requires p_bits and q_bits')
    ids = rec.get('id')
    if isinstance(ids, str) and ' ' in ids:
        errors.append('id may not contain spaces')
    return errors


def append_record(path, rec, *, unique=True):
    """Append one validated record; refuse duplicate IDs by default."""
    errors = validate_record(rec)
    if errors:
        raise RecordError('; '.join(errors))
    if unique and os.path.exists(path):
        seen = {r.get('id') for r in load_records(path)}
        if rec['id'] in seen:
            raise RecordError(f"duplicate id {rec['id']!r} in {path}")
    parent = os.path.dirname(os.path.abspath(path))
    if parent:
        os.makedirs(parent, exist_ok=True)
    line = json.dumps(rec, ensure_ascii=False, separators=(',', ':'),
                      allow_nan=False)
    with open(path, 'a', encoding='utf-8', newline='\n') as fh:
        fh.write(line + '\n')
        fh.flush()
        os.fsync(fh.fileno())
    return rec


def load_records(path):
    out = []
    with open(path, encoding='utf-8') as fh:
        for lineno, raw in enumerate(fh, 1):
            if not raw.strip():
                continue
            try:
                out.append(json.loads(raw))
            except json.JSONDecodeError as exc:
                raise RecordError(f'{path}:{lineno}: invalid JSON') from exc
    return out


def check_file(path, *, unique=True, require_commit=False):
    """Validate every row; return (records, errors)."""
    try:
        records = load_records(path)
    except (OSError, RecordError) as exc:
        return [], [str(exc)]
    errors = []
    seen = set()
    for i, rec in enumerate(records, 1):
        for err in validate_record(rec):
            errors.append(f'row {i}: {err}')
        rid = rec.get('id')
        if unique and rid in seen:
            errors.append(f'row {i}: duplicate id {rid!r}')
        seen.add(rid)
        if require_commit and rec.get('code_commit') in (None, '', 'unknown'):
            errors.append(f'row {i}: code_commit is required')
    return records, errors
