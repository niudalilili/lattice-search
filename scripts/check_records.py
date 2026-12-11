"""Validate experiment records.

Usage:
    python scripts/check_records.py [path] [--strict] [--unique] [--require-commit]

Schema is detected per file: schema_version=2 uses lattice_search.release_records;
legacy files use the historical experiment validator. Historical files may
contain duplicate IDs; only release files should be checked with --unique.
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import experiment as ex  # noqa: E402
from lattice_search import release_records as rr  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('path', nargs='?', default='notes/experiments.jsonl')
    ap.add_argument('--strict', action='store_true',
                    help='non-zero exit on any error')
    ap.add_argument('--unique', action='store_true',
                    help='reject duplicate IDs (release data)')
    ap.add_argument('--require-commit', action='store_true',
                    help='require schema-v2 code_commit')
    args = ap.parse_args(argv)

    path = args.path
    if not os.path.exists(path):
        print(f'missing: {path}')
        return 2

    rows = []
    with open(path, encoding='utf-8') as fh:
        for lineno, raw in enumerate(fh, 1):
            if not raw.strip():
                continue
            try:
                rows.append(json.loads(raw))
            except json.JSONDecodeError as exc:
                print(f'{path}:{lineno}: invalid JSON: {exc}')
                if args.strict:
                    return 1

    is_v2 = bool(rows) and rows[0].get('schema_version') == 2
    if is_v2:
        records, errors = rr.check_file(
            path, unique=args.unique, require_commit=args.require_commit)
        print(f'{path}: schema v2, {len(records)} record(s)')
    else:
        errors = []
        ids = []
        for i, rec in enumerate(rows, 1):
            for err in ex.validate(rec):
                errors.append(f'row {i}: {err}')
            ids.append(rec.get('id'))
        if args.unique:
            seen = set()
            for i, rid in enumerate(ids, 1):
                if rid in seen:
                    errors.append(f'row {i}: duplicate id {rid!r}')
                seen.add(rid)
        print(f'{path}: legacy schema, {len(rows)} record(s)')

    if errors:
        print(f'invalid: {len(errors)}')
        for err in errors[:20]:
            print('  ' + err)
        if len(errors) > 20:
            print(f'  ... {len(errors) - 20} more')
        return 1 if args.strict else 0
    print('invalid: 0')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
