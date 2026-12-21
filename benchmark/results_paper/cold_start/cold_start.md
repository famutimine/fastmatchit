# fastmatchit start-up cost (1,000 units)

Date: 2026-12-21 07:53; fastmatchit 0.1.9; threads: default (all)

| method | Numba cache | import (s) | first call (s) | second call (s) |
|---|---|---|---|---|
| nearest | empty cache | 2.09 | 3.35 | 0.007 |
| nearest | cached | 2.08 | 0.30 | 0.005 |
| nearest_caliper | empty cache | 2.10 | 3.41 | 0.009 |
| nearest_caliper | cached | 2.02 | 0.28 | 0.007 |
| nearest_ratio2 | empty cache | 2.01 | 3.40 | 0.006 |
| nearest_ratio2 | cached | 2.06 | 0.29 | 0.005 |
| nearest_replace | empty cache | 2.15 | 4.54 | 0.006 |
| nearest_replace | cached | 2.04 | 0.34 | 0.007 |
| nearest_exact | empty cache | 2.12 | 3.45 | 0.006 |
| nearest_exact | cached | 2.01 | 0.28 | 0.006 |
| nearest_mahal | empty cache | 2.10 | 3.32 | 0.007 |
| nearest_mahal | cached | 2.15 | 0.28 | 0.007 |
| optimal | empty cache | 2.10 | 3.43 | 0.007 |
| optimal | cached | 2.05 | 0.29 | 0.006 |
| full | empty cache | 2.09 | 7.26 | 0.007 |
| full | cached | 2.00 | 0.54 | 0.017 |
| quick | empty cache | 2.07 | 1.15 | 0.006 |
| quick | cached | 2.04 | 0.29 | 0.005 |
| subclass | empty cache | 2.16 | 0.06 | 0.005 |
| subclass | cached | 2.16 | 0.05 | 0.005 |
| cem | empty cache | 2.10 | 0.01 | 0.005 |
| cem | cached | 2.07 | 0.01 | 0.005 |
| summary | empty cache | 1.99 | 6.86 | 0.012 |
| summary | cached | 2.06 | 0.35 | 0.012 |
| optimal_exact_blk | empty cache | 2.08 | 3.56 | 0.019 |
| optimal_exact_blk | cached | 2.02 | 0.29 | 0.020 |
| full_exact_blk | empty cache | 2.15 | 7.21 | 0.088 |
| full_exact_blk | cached | 2.08 | 0.51 | 0.090 |
| full_caliper | empty cache | 2.01 | 6.65 | 0.008 |
| full_caliper | cached | 1.98 | 0.45 | 0.008 |
| nearest_mahal_exact_blk | empty cache | 2.02 | 3.33 | 0.005 |
| nearest_mahal_exact_blk | cached | 2.05 | 0.32 | 0.007 |
