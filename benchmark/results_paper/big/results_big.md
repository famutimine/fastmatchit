# fastmatchit at scale: 2,000,000 treated, 20,000,000 control, 20 covariates

| Method | Status | matchit() seconds | Extra step seconds | Matched units | Peak memory (GB) |
|---|---|---|---|---|---|
| nearest | ok | 80.7 |  | 4,000,000 | 5.36 |
| nearest_caliper | ok | 80.5 |  | 3,995,038 | 5.36 |
| nearest_ratio2 | ok | 81.6 |  | 6,000,000 | 5.37 |
| nearest_replace | ok | 75.2 |  | 3,753,558 | 5.37 |
| nearest_exact | ok | 81.6 |  | 4,000,000 | 5.38 |
| nearest_mahvars3 | ok | 103.9 |  | 4,000,000 | 7.52 |
| optimal | ok | 82.3 |  | 4,000,000 | 5.71 |
| full | ok | 317.0 |  | 22,000,000 | 7.83 |
| quick | ok | 85.0 |  | 22,000,000 | 6.70 |
| subclass | ok | 69.4 |  | 22,000,000 | 5.11 |
| exact | ok | 3.7 |  | 22,000,000 | 4.29 |
| cem | ok | 43.5 |  | 10,426,468 | 8.43 |
| summary | ok | 79.2 | 305.5 | 4,000,000 | 6.15 |
| estimate_effect | ok | 78.4 | 56.9 | 4,000,000 | 8.41 |

Extra step: summary() for `summary`, estimate_effect() for `estimate_effect`.
Each method was run once in a fresh process; Numba compilation is excluded.
