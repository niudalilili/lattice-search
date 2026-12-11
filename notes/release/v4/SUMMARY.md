# Release v4 data summary

Generated: 2026-12-11T07:19:26.850627+00:00

Source: `notes/release/v4/`. This file is generated; do not hand-edit.

## Headline cell

`1024-bit, m=4, t=1, delta=0.265, custom_all_yshift_e`

| seed | recovered | margin | wall s | LLL calls |
|---:|:---:|---:|---:|---:|
| 1 | True | -50.217 | 2.72 | 1 |
| 5 | True | -48.356 | 3.03 | 1 |
| 11 | True | -49.598 | 2.731 | 1 |
| 2024 | True | -49.898 | 2.512 | 1 |

Success: 4/4

## Benchmark (fixed seed, 5 repeats)

- wall median: 3.192 s; max: 3.302 s
- LLL median: 0.0380 s; max: 0.0431 s

## 512-bit multi-seed grid

| m | t | delta | successes |
|---:|---:|---:|---:|
| 3 | 0 | 0.245 | 5/5 |
| 3 | 0 | 0.250 | 0/5 |
| 3 | 0 | 0.260 | 0/5 |
| 3 | 0 | 0.265 | 0/5 |
| 3 | 0 | 0.267 | 0/5 |
| 3 | 1 | 0.245 | 5/5 |
| 3 | 1 | 0.250 | 5/5 |
| 3 | 1 | 0.260 | 5/5 |
| 3 | 1 | 0.265 | 0/5 |
| 3 | 1 | 0.267 | 0/5 |
| 4 | 0 | 0.245 | 5/5 |
| 4 | 0 | 0.250 | 0/5 |
| 4 | 0 | 0.260 | 0/5 |
| 4 | 0 | 0.265 | 0/5 |
| 4 | 0 | 0.267 | 0/5 |
| 4 | 1 | 0.245 | 5/5 |
| 4 | 1 | 0.250 | 5/5 |
| 4 | 1 | 0.260 | 5/5 |
| 4 | 1 | 0.265 | 5/5 |
| 4 | 1 | 0.267 | 2/5 |
| 5 | 0 | 0.245 | 5/5 |
| 5 | 0 | 0.250 | 0/5 |
| 5 | 0 | 0.260 | 0/5 |
| 5 | 0 | 0.265 | 0/5 |
| 5 | 0 | 0.267 | 0/5 |
| 5 | 1 | 0.245 | 5/5 |
| 5 | 1 | 0.250 | 5/5 |
| 5 | 1 | 0.260 | 5/5 |
| 5 | 1 | 0.265 | 5/5 |
| 5 | 1 | 0.267 | 5/5 |

## Information -> delta at delta=0.2929 (512-bit)

| known bits | successes |
|---:|---:|
| 20 | 3/5 |
| 24 | 5/5 |
| 25 | 5/5 |
| 26 | 5/5 |
| 32 | 5/5 |

## HM candidate geometry

| variant | m | rows | cols | rank | kind |
|---|---:|---:|---:|---:|---|
| hm_xy_expanded | 2 | 10 | 14 | 10 | rect_full_row_rank |
| hm_xy_expanded | 3 | 20 | 28 | 20 | rect_full_row_rank |
| hm_xy_expanded | 4 | 35 | 47 | 34 | rank_deficient |
| hm_uxy_formal | 1 | 5 | 6 | 5 | rect_full_row_rank |
| hm_uxy_formal | 2 | 9 | 12 | 9 | rect_full_row_rank |
| hm_uxy_formal | 3 | 14 | 20 | 14 | rect_full_row_rank |

## Fixed-rank subset search

| m | t | target rank | found | best margin | complete |
|---:|---:|---:|:---:|---:|:---:|
| 2 | 0 | 2 | 2 | -2.242 | True |
| 2 | 0 | 5 | 5 | -4.548 | True |
| 2 | 0 | 6 | 6 | -4.532 | True |
| 2 | 1 | 2 | 2 | -2.242 | True |
| 2 | 1 | 5 | 5 | -4.548 | True |
| 2 | 1 | 9 | 9 | -11.662 | True |
| 3 | 0 | 2 | 2 | -2.242 | True |
| 3 | 0 | 5 | 5 | -4.548 | True |
| 3 | 0 | 10 | 10 | -6.895 | True |
| 3 | 1 | 2 | 2 | -2.242 | True |
| 3 | 1 | 5 | 5 | -4.548 | True |
| 3 | 1 | 14 | 14 | -11.212 | True |
| 4 | 0 | 2 | 2 | -2.242 | True |
| 4 | 0 | 5 | 5 | -4.548 | True |
| 4 | 0 | 15 | 15 | -9.432 | True |
| 4 | 1 | 2 | 2 | -2.242 | True |
| 4 | 1 | 5 | 5 | -4.548 | False |
| 4 | 1 | 20 | 20 | -11.704 | True |

