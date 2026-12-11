"""Render the release-v4 data into a compact, traceable Markdown summary."""
from __future__ import annotations

import json
import os
import statistics
import sys
from collections import defaultdict
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, 'notes', 'release', 'v4')


def load(name):
    path = os.path.join(DATA, name)
    if not os.path.exists(path):
        return []
    with open(path, encoding='utf-8') as fh:
        return [json.loads(line) for line in fh if line.strip()]


def main(out=None):
    attack = load('experiments.jsonl')
    info = load('info_delta.jsonl')
    hm = load('hm_geometry.jsonl')
    sub = load('sublattice_search.jsonl')
    lines = ['# Release v4 data summary', '',
             f'Generated: {datetime.now(timezone.utc).isoformat()}', '',
             'Source: `notes/release/v4/`. This file is generated; do not hand-edit.',
             '']

    head = [r for r in attack if r['params']['bits'] == 1024
            and r['params']['delta'] == 0.265
            and '-r' not in r['id']]
    lines += ['## Headline cell', '',
              '`1024-bit, m=4, t=1, delta=0.265, custom_all_yshift_e`', '',
              '| seed | recovered | margin | wall s | LLL calls |',
              '|---:|:---:|---:|---:|---:|']
    for r in sorted(head, key=lambda x: x['instance']['seed']):
        lines.append('| {seed} | {rec} | {margin} | {wall} | {lll} |'.format(
            seed=r['instance']['seed'], rec=r['recovery']['recovered'],
            margin=r['condition']['margin_bits'],
            wall=r['run']['wall_seconds'], lll=r['run']['lll_calls']))
    lines += ['', f'Success: {sum(r["recovery"]["recovered"] for r in head)}/{len(head)}', '']

    bench = [r for r in attack if '-r' in r['id']]
    if bench:
        walls = sorted(r['run']['wall_seconds'] for r in bench)
        reduces = sorted(r['run']['reduce_seconds'] for r in bench)
        lines += ['## Benchmark (fixed seed, 5 repeats)', '',
                  f'- wall median: {statistics.median(walls):.3f} s; max: {max(walls):.3f} s',
                  f'- LLL median: {statistics.median(reduces):.4f} s; max: {max(reduces):.4f} s',
                  '']

    grid = [r for r in attack if r['params']['bits'] == 512]
    if grid:
        by = defaultdict(list)
        for r in grid:
            p = r['params']
            by[(p['m'], p['t'], p['delta'])].append(r['recovery']['recovered'])
        lines += ['## 512-bit multi-seed grid', '',
                  '| m | t | delta | successes |',
                  '|---:|---:|---:|---:|']
        for key in sorted(by):
            vals = by[key]
            lines.append(f'| {key[0]} | {key[1]} | {key[2]:.3f} | '
                         f'{sum(vals)}/{len(vals)} |')
        lines.append('')

    if info:
        by = defaultdict(list)
        for r in info:
            by[r['params']['known_bits']].append(r['recovery']['recovered'])
        lines += ['## Information -> delta at delta=0.2929 (512-bit)', '',
                  '| known bits | successes |', '|---:|---:|']
        for kb in sorted(by):
            lines.append(f'| {kb} | {sum(by[kb])}/{len(by[kb])} |')
        lines.append('')

    if hm:
        lines += ['## HM candidate geometry', '',
                  '| variant | m | rows | cols | rank | kind |',
                  '|---|---:|---:|---:|---:|---|']
        for r in hm:
            lines.append('| {variant} | {m} | {rows} | {cols} | {rank} | {kind} |'
                         .format(**r))
        lines.append('')

    if sub:
        lines += ['## Fixed-rank subset search', '',
                  '| m | t | target rank | found | best margin | complete |',
                  '|---:|---:|---:|:---:|---:|:---:|']
        for r in sub:
            lines.append(
                f"| {r['m']} | {r['t']} | {r['target_rank']} | "
                f"{r['best_size']} | {r['best_margin']:.3f} | {r['complete']} |")
        lines.append('')

    text = '\n'.join(lines) + '\n'
    out = out or os.path.join(DATA, 'SUMMARY.md')
    with open(out, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(text)
    print(out)
    return 0


if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1] if len(sys.argv) > 1 else None))
