# fastmatchit at scale: 2,000,000 treated, 20,000,000 control, 20 covariates

| Method | Status | matchit() seconds | Extra step seconds | Matched units | Peak memory (GB) |
|---|---|---|---|---|---|
| nearest | ok | 82.8 |  | 4,000,000 | 5.36 |
| nearest_caliper | ok | 80.3 |  | 3,995,038 | 5.36 |
| nearest_ratio2 | ok | 83.4 |  | 6,000,000 | 5.37 |
| nearest_replace | ok | 76.4 |  | 3,753,558 | 5.37 |
| nearest_exact | ok | 82.7 |  | 4,000,000 | 5.38 |
| nearest_mahvars3 | ok | 105.6 |  | 4,000,000 | 7.52 |
| optimal | ok | 83.0 |  | 4,000,000 | 5.71 |
| full | ok | 313.6 |  | 22,000,000 | 7.70 |
| quick | ok | 85.6 |  | 22,000,000 | 6.70 |
| subclass | ok | 70.1 |  | 22,000,000 | 5.11 |
| exact | ok | 3.7 |  | 22,000,000 | 4.29 |
| cem | ok | 44.6 |  | 10,426,468 | 8.43 |
| summary | ok | 79.8 | 311.6 | 4,000,000 | 6.17 |
| estimate_effect | ok | 79.5 | 63.3 | 4,000,000 | 8.43 |

Extra step: summary() for `summary`, estimate_effect() for `estimate_effect`.
Each method was run once in a fresh process; Numba compilation is excluded.
