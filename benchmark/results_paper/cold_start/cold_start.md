# fastmatchit start-up cost (1,000 units)

Date: 2026-12-16 06:42; fastmatchit 0.1.5; threads: default (all)

| method | Numba cache | import (s) | first call (s) | second call (s) |
|---|---|---|---|---|
| nearest | empty cache | 1.92 | 3.24 | 0.005 |
| nearest | cached | 2.03 | 0.29 | 0.005 |
| nearest_caliper | empty cache | 1.97 | 3.18 | 0.006 |
| nearest_caliper | cached | 1.91 | 0.29 | 0.005 |
| nearest_ratio2 | empty cache | 1.93 | 3.23 | 0.005 |
| nearest_ratio2 | cached | 1.91 | 0.27 | 0.005 |
| nearest_replace | empty cache | 1.97 | 4.35 | 0.006 |
| nearest_replace | cached | 1.98 | 0.39 | 0.007 |
| nearest_exact | empty cache | 1.90 | 3.21 | 0.006 |
| nearest_exact | cached | 1.98 | 0.28 | 0.006 |
| nearest_mahal | empty cache | 1.99 | 3.18 | 0.008 |
| nearest_mahal | cached | 1.91 | 0.29 | 0.007 |
| optimal | empty cache | 1.95 | 3.29 | 0.007 |
| optimal | cached | 1.92 | 0.28 | 0.006 |
| full | empty cache | 1.98 | 6.92 | 0.007 |
| full | cached | 1.94 | 0.43 | 0.008 |
| quick | empty cache | 1.97 | 1.11 | 0.005 |
| quick | cached | 1.95 | 0.28 | 0.005 |
| subclass | empty cache | 1.95 | 0.05 | 0.005 |
| subclass | cached | 1.95 | 0.06 | 0.006 |
| cem | empty cache | 1.97 | 0.01 | 0.005 |
| cem | cached | 1.90 | 0.01 | 0.005 |
| summary | empty cache | 1.87 | 6.38 | 0.012 |
| summary | cached | 1.91 | 0.33 | 0.012 |
