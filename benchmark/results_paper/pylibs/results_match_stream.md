# Python matching libraries on the benchmark data

Versions: python 3.12.9, fastmatchit 0.1.6, pymatchit-causal 0.6.1, cohortmatch 0.1.0, psmpy 0.3.16, pysmatch 2.3.0, causalml 0.18.0, match-stream 0.1.0
Machine: Windows-11-10.0.26300-SP0; date 2026-12-20 08:51

First and steady: median over fresh processes of the first matching call and of the later calls in the same process, including propensity score estimation (import and data loading excluded). Max |SMD|: largest absolute standardized mean difference over covariates after matching. vs R: agreement with R MatchIt on the same data and settings.

| n | library | method | first (s) | steady (s) | matched | max abs SMD | same units as R | vs R MatchIt |
|---|---|---|---|---|---|---|---|---|
| 1,000 | match-stream | nearest | 2.479 | 0.220 | 576 | 0.148 | yes | identical weights |
| 1,000 | match-stream | nearest_caliper | 2.279 | 0.213 | 518 | 0.114 | yes | identical weights |
| 1,000 | match-stream | nearest_ratio2 | 2.235 | 0.209 | 864 | 0.353 | yes | identical weights |
| 1,000 | match-stream | nearest_replace | 2.298 | 0.210 | 480 | 0.150 | yes | identical weights |
| 1,000 | match-stream | nearest_exact | 2.218 | 0.218 | 576 | 0.119 | yes | identical weights |
| 1,000 | match-stream | nearest_mahal | 0.418 | 0.054 | 576 | 0.279 | yes | identical weights |
| 1,000 | match-stream | cem | 0.013 | 0.006 | 196 | 0.128 | yes | identical weights |
| 10,000 | match-stream | nearest | 2.345 | 0.260 | 5,630 | 0.111 | yes | identical weights |
| 10,000 | match-stream | nearest_caliper | 2.330 | 0.263 | 5,190 | 0.038 | yes | identical weights |
| 10,000 | match-stream | nearest_ratio2 | 2.381 | 0.260 | 8,445 | 0.349 | yes | identical weights |
| 10,000 | match-stream | nearest_replace | 2.386 | 0.257 | 4,696 | 0.032 | yes | identical weights |
| 10,000 | match-stream | nearest_exact | 2.184 | 0.256 | 5,630 | 0.094 | yes | identical weights |
| 10,000 | match-stream | nearest_mahal | 0.398 | 0.078 | 5,630 | 0.198 | yes | identical weights |
| 10,000 | match-stream | cem | 0.014 | 0.007 | 7,337 | 0.143 | yes | identical weights |
| 100,000 | match-stream | nearest | 2.257 | 0.379 | 55,558 | 0.067 | yes | identical weights |
| 100,000 | match-stream | nearest_caliper | 2.326 | 0.383 | 52,314 | 0.012 | yes | identical weights |
| 100,000 | match-stream | nearest_ratio2 | 2.249 | 0.396 | 83,337 | 0.298 | yes | identical weights |
| 100,000 | match-stream | nearest_replace | 2.254 | 0.379 | 46,537 | 0.011 | yes | identical weights |
| 100,000 | match-stream | nearest_exact | 2.274 | 0.383 | 55,558 | 0.078 | yes | identical weights |
| 100,000 | match-stream | nearest_mahal | 1.288 | 0.962 | 55,558 | 0.119 | yes | identical weights |
| 100,000 | match-stream | cem | 0.024 | 0.015 | 94,797 | 0.166 | yes | identical weights |
