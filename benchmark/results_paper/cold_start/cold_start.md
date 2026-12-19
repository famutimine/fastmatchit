# fastmatchit start-up cost (1,000 units)

Date: 2026-12-19 14:08; fastmatchit 0.1.6; threads: default (all)

| method | Numba cache | import (s) | first call (s) | second call (s) |
|---|---|---|---|---|
| nearest | empty cache | 1.97 | 3.58 | 0.008 |
| nearest | cached | 1.89 | 0.30 | 0.005 |
| nearest_caliper | empty cache | 2.05 | 3.45 | 0.005 |
| nearest_caliper | cached | 1.99 | 0.29 | 0.005 |
| nearest_ratio2 | empty cache | 2.06 | 3.47 | 0.009 |
| nearest_ratio2 | cached | 1.94 | 0.28 | 0.005 |
| nearest_replace | empty cache | 1.97 | 4.78 | 0.006 |
| nearest_replace | cached | 1.93 | 0.33 | 0.008 |
| nearest_exact | empty cache | 2.06 | 3.42 | 0.006 |
| nearest_exact | cached | 2.02 | 0.28 | 0.006 |
| nearest_mahal | empty cache | 2.04 | 3.37 | 0.011 |
| nearest_mahal | cached | 1.95 | 0.32 | 0.010 |
| optimal | empty cache | 1.97 | 3.56 | 0.006 |
| optimal | cached | 1.94 | 0.29 | 0.006 |
| full | empty cache | 2.04 | 7.42 | 0.007 |
| full | cached | 1.92 | 0.49 | 0.014 |
| quick | empty cache | 2.08 | 1.16 | 0.005 |
| quick | cached | 2.13 | 0.30 | 0.005 |
| subclass | empty cache | 2.03 | 0.05 | 0.005 |
| subclass | cached | 2.06 | 0.06 | 0.006 |
| cem | empty cache | 2.07 | 0.01 | 0.005 |
| cem | cached | 1.93 | 0.01 | 0.006 |
| summary | empty cache | 1.88 | 6.79 | 0.012 |
| summary | cached | 1.96 | 0.35 | 0.012 |
| optimal_exact_blk | empty cache | 2.00 | 3.60 | 0.018 |
| optimal_exact_blk | cached | 1.94 | 0.29 | 0.018 |
| full_exact_blk | empty cache | 2.03 | 7.45 | 0.091 |
| full_exact_blk | cached | 1.93 | 0.61 | 0.146 |
| full_caliper | empty cache | 1.97 | 6.74 | 0.008 |
| full_caliper | cached | 1.94 | 0.41 | 0.011 |
| nearest_mahal_exact_blk | empty cache | 2.05 | 3.41 | 0.006 |
| nearest_mahal_exact_blk | cached | 1.96 | 0.35 | 0.008 |
