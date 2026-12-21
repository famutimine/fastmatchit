# fastmatchit start-up cost (1,000 units)

Date: 2026-12-20 22:28; fastmatchit 0.1.8; threads: default (all)

| method | Numba cache | import (s) | first call (s) | second call (s) |
|---|---|---|---|---|
| nearest | empty cache | 2.07 | 3.69 | 0.005 |
| nearest | cached | 2.01 | 0.28 | 0.006 |
| nearest_caliper | empty cache | 2.07 | 3.40 | 0.006 |
| nearest_caliper | cached | 2.02 | 0.28 | 0.005 |
| nearest_ratio2 | empty cache | 2.09 | 3.36 | 0.005 |
| nearest_ratio2 | cached | 2.05 | 0.28 | 0.005 |
| nearest_replace | empty cache | 2.08 | 4.71 | 0.006 |
| nearest_replace | cached | 1.97 | 0.34 | 0.008 |
| nearest_exact | empty cache | 2.18 | 3.42 | 0.007 |
| nearest_exact | cached | 2.05 | 0.28 | 0.007 |
| nearest_mahal | empty cache | 2.09 | 3.45 | 0.007 |
| nearest_mahal | cached | 2.04 | 0.28 | 0.007 |
| optimal | empty cache | 2.11 | 3.59 | 0.007 |
| optimal | cached | 1.98 | 0.29 | 0.006 |
| full | empty cache | 2.05 | 7.29 | 0.008 |
| full | cached | 1.96 | 0.59 | 0.008 |
| quick | empty cache | 2.07 | 1.15 | 0.006 |
| quick | cached | 2.05 | 0.29 | 0.005 |
| subclass | empty cache | 2.09 | 0.06 | 0.005 |
| subclass | cached | 2.10 | 0.05 | 0.005 |
| cem | empty cache | 2.05 | 0.01 | 0.005 |
| cem | cached | 1.98 | 0.01 | 0.005 |
| summary | empty cache | 1.97 | 6.78 | 0.012 |
| summary | cached | 2.01 | 0.33 | 0.012 |
| optimal_exact_blk | empty cache | 2.04 | 3.46 | 0.019 |
| optimal_exact_blk | cached | 1.99 | 0.30 | 0.019 |
| full_exact_blk | empty cache | 2.06 | 7.35 | 0.090 |
| full_exact_blk | cached | 2.03 | 0.54 | 0.106 |
| full_caliper | empty cache | 1.94 | 6.75 | 0.008 |
| full_caliper | cached | 1.94 | 0.46 | 0.008 |
| nearest_mahal_exact_blk | empty cache | 2.10 | 3.43 | 0.005 |
| nearest_mahal_exact_blk | cached | 2.02 | 0.31 | 0.006 |
