# fastmatchit at scale: 2,000,000 treated, 20,000,000 control, 20 covariates

| Method | Status | matchit() seconds | Extra step seconds | Matched units | Peak memory (GB) |
|---|---|---|---|---|---|
| nearest | ok | 80.4 |  | 4,000,000 | 5.36 |
| nearest_caliper | ok | 79.7 |  | 3,995,038 | 5.36 |
| nearest_ratio2 | ok | 82.7 |  | 6,000,000 | 5.37 |
| nearest_replace | ok | 76.6 |  | 3,753,558 | 5.35 |
| nearest_exact | ok | 82.5 |  | 4,000,000 | 5.38 |
| optimal | ok | 84.1 |  | 4,000,000 | 5.76 |
| full | ok | 300.8 |  | 22,000,000 | 8.28 |
| quick | ok | 86.0 |  | 22,000,000 | 6.73 |
| subclass | ok | 70.7 |  | 22,000,000 | 5.11 |
| exact | ok | 3.8 |  | 22,000,000 | 4.29 |
| cem | ok | 42.7 |  | 10,426,468 | 9.47 |
| summary | ok | 80.3 | 308.5 | 4,000,000 | 6.11 |
| estimate_effect | ok | 78.8 | 6.5 | 4,000,000 | 7.56 |

Extra step: summary() for `summary`, estimate_effect() for `estimate_effect`.
Each method was run once in a fresh process; Numba compilation is excluded.
