# Python matching libraries on the benchmark data

Versions: fastmatchit 0.1.9, pymatchit-causal 0.6.1, cohortmatch 0.1.0, psmpy 0.3.16, pysmatch 2.3.0, causalml 0.18.0, match-stream 0.1.0
Machine: Windows-11-10.0.26300-SP0; runs: 2026-12-19 18:00 (fastmatchit, pymatchit-causal, cohortmatch, psmpy, pysmatch, causalml); 2026-12-20 08:51 (match-stream); 2026-12-20 13:31 (match-stream); 2026-12-20 22:51 (fastmatchit); 2026-12-21 08:17 (fastmatchit)

First and steady: median over fresh processes of the first matching call and of the later calls in the same process, including propensity score estimation (import and data loading excluded). Max |SMD|: largest absolute standardized mean difference over covariates after matching. vs R: agreement with R MatchIt on the same data and settings.

| n | library | method | first (s) | steady (s) | matched | max abs SMD | same units as R | vs R MatchIt |
|---|---|---|---|---|---|---|---|---|
| 1,000 | fastmatchit | nearest | 0.323 | 0.005 | 576 | 0.148 | yes | identical weights |
| 1,000 | fastmatchit | nearest_caliper | 0.297 | 0.006 | 518 | 0.114 | yes | identical weights |
| 1,000 | fastmatchit | nearest_ratio2 | 0.297 | 0.006 | 864 | 0.353 | yes | identical weights |
| 1,000 | fastmatchit | nearest_replace | 0.366 | 0.008 | 480 | 0.150 | yes | identical weights |
| 1,000 | fastmatchit | nearest_exact | 0.295 | 0.007 | 576 | 0.119 | yes | identical weights |
| 1,000 | fastmatchit | nearest_mahal | 0.297 | 0.007 | 576 | 0.279 | yes | identical weights |
| 1,000 | fastmatchit | optimal | 0.321 | 0.007 | 576 | 0.126 | no | total distance py/R = 0.998662 |
| 1,000 | fastmatchit | full | 0.525 | 0.008 | 1,000 | 0.089 | yes | total distance py/R = 0.981952 |
| 1,000 | fastmatchit | subclass | 0.057 | 0.005 | 1,000 | 0.057 | yes | identical weights |
| 1,000 | fastmatchit | cem | 0.008 | 0.006 | 196 | 0.128 | yes | identical weights |
| 1,000 | pymatchit-causal | nearest | 0.150 | 0.071 | 576 | 0.148 | yes | identical weights |
| 1,000 | pymatchit-causal | nearest_caliper | 0.141 | 0.066 | 518 | 0.114 | yes | identical weights |
| 1,000 | pymatchit-causal | nearest_ratio2 | 0.188 | 0.115 | 864 | 0.353 | yes | same weights up to a constant per group |
| 1,000 | pymatchit-causal | nearest_replace | 0.055 | 0.043 | 480 | 0.150 | yes | same weights up to a constant per group |
| 1,000 | pymatchit-causal | nearest_exact | 0.188 | 0.095 | 576 | 0.119 | yes | identical weights |
| 1,000 | pymatchit-causal | nearest_mahal | 0.061 | 0.056 | 576 | 0.297 | no | weights differ (max 1, 18 units) |
| 1,000 | pymatchit-causal | optimal | 0.059 | 0.054 | 576 | 0.126 | no | total distance py/R = 0.998662 |
| 1,000 | pymatchit-causal | full | 0.084 | 0.079 | 1,000 | 0.079 | yes | total distance py/R = 0.981952 |
| 1,000 | pymatchit-causal | subclass | 0.039 | 0.033 | 1,000 | 0.057 | yes | same weights up to a constant per group |
| 1,000 | pymatchit-causal | cem | 0.376 | 0.381 | 196 | 0.128 | yes | same weights up to a constant per group |
| 1,000 | cohortmatch | nearest | 0.071 | 0.052 | 576 | 0.132 | no | weights differ (max 1, 64 units) |
| 1,000 | cohortmatch | nearest_caliper | 0.090 | 0.074 | 516 | 0.091 | no | weights differ (max 1, 102 units) |
| 1,000 | cohortmatch | nearest_ratio2 | 0.075 | 0.057 | 864 | 0.358 | no | weights differ (max 1, 10 units) |
| 1,000 | cohortmatch | nearest_replace | 0.061 | 0.046 | 478 | 0.150 | no | weights differ (max 1.3, 228 units) |
| 1,000 | cohortmatch | nearest_exact | 0.077 | 0.068 | 576 | 0.143 | no | weights differ (max 1, 24 units) |
| 1,000 | cohortmatch | nearest_mahal | 0.079 | 0.066 | 576 | 0.297 | no | weights differ (max 1, 18 units) |
| 1,000 | cohortmatch | optimal | 0.170 | 0.182 | 576 | 0.120 | no | matched py/R = 576/576 |
| 1,000 | cohortmatch | subclass | 0.081 | 0.071 | 1,000 | 0.094 | yes | weights differ (max 2.4, 688 units) |
| 1,000 | cohortmatch | cem | 0.101 | 0.082 | 196 | 0.128 | yes | identical weights |
| 1,000 | psmpy | nearest | 0.231 | 0.174 | 576 | 0.127 | no | weights differ (max 1, 162 units) |
| 1,000 | psmpy | nearest_replace | 0.099 | 0.037 | 481 | 0.175 | no | weights differ (max 5, 300 units) |
| 1,000 | pysmatch | nearest | 0.089 | 0.031 | 576 | 0.130 | no | weights differ (max 1, 192 units) |
| 1,000 | pysmatch | nearest_replace | 0.088 | 0.029 | 483 | 0.167 | no | weights differ (max 5, 315 units) |
| 1,000 | causalml | nearest | 0.222 | 0.138 | 576 | 0.116 | no | weights differ (max 1, 68 units) |
| 1,000 | causalml | nearest_ratio2 | 0.197 | 0.162 | 864 | 0.354 | no | weights differ (max 1, 6 units) |
| 1,000 | causalml | nearest_replace | 0.080 | 0.029 | 468 | 0.144 | no | weights differ (max 5, 230 units) |
| 1,000 | match-stream | nearest | 2.370 | 0.215 | 576 | 0.148 | yes | identical weights |
| 1,000 | match-stream | nearest_caliper | 2.197 | 0.216 | 518 | 0.114 | yes | identical weights |
| 1,000 | match-stream | nearest_ratio2 | 2.226 | 0.212 | 864 | 0.353 | yes | identical weights |
| 1,000 | match-stream | nearest_replace | 2.259 | 0.213 | 480 | 0.150 | yes | identical weights |
| 1,000 | match-stream | nearest_exact | 2.216 | 0.215 | 576 | 0.119 | yes | identical weights |
| 1,000 | match-stream | nearest_mahal | 0.387 | 0.053 | 576 | 0.279 | yes | identical weights |
| 1,000 | match-stream | cem | 0.012 | 0.006 | 196 | 0.128 | yes | identical weights |
| 10,000 | fastmatchit | nearest | 0.305 | 0.018 | 5,630 | 0.111 | yes | identical weights |
| 10,000 | fastmatchit | nearest_caliper | 0.307 | 0.015 | 5,190 | 0.038 | yes | identical weights |
| 10,000 | fastmatchit | nearest_ratio2 | 0.311 | 0.015 | 8,445 | 0.349 | yes | identical weights |
| 10,000 | fastmatchit | nearest_replace | 0.359 | 0.019 | 4,696 | 0.032 | yes | identical weights |
| 10,000 | fastmatchit | nearest_exact | 0.367 | 0.021 | 5,630 | 0.094 | yes | identical weights |
| 10,000 | fastmatchit | nearest_mahal | 0.680 | 0.335 | 5,630 | 0.198 | yes | identical weights |
| 10,000 | fastmatchit | optimal | 0.383 | 0.034 | 5,630 | 0.111 | no | total distance py/R = 0.999196 |
| 10,000 | fastmatchit | full | 0.434 | 0.046 | 10,000 | 0.033 | yes | total distance py/R = 0.709960 |
| 10,000 | fastmatchit | subclass | 0.069 | 0.014 | 10,000 | 0.047 | yes | identical weights |
| 10,000 | fastmatchit | cem | 0.012 | 0.009 | 7,337 | 0.143 | yes | identical weights |
| 10,000 | pymatchit-causal | nearest | 1.224 | 1.152 | 5,630 | 0.111 | yes | identical weights |
| 10,000 | pymatchit-causal | nearest_caliper | 1.112 | 1.031 | 5,190 | 0.038 | yes | identical weights |
| 10,000 | pymatchit-causal | nearest_ratio2 | 3.203 | 3.127 | 8,445 | 0.349 | yes | same weights up to a constant per group |
| 10,000 | pymatchit-causal | nearest_replace | 0.174 | 0.163 | 4,696 | 0.032 | yes | same weights up to a constant per group |
| 10,000 | pymatchit-causal | nearest_exact | 0.806 | 0.728 | 5,630 | 0.094 | yes | identical weights |
| 10,000 | pymatchit-causal | nearest_mahal | 1.869 | 1.876 | 5,630 | 0.206 | no | weights differ (max 1, 198 units) |
| 10,000 | pymatchit-causal | optimal | 4.936 | 4.946 | 5,630 | 0.111 | no | total distance py/R = 0.999196 |
| 10,000 | pymatchit-causal | full | 0.854 | 0.851 | 10,000 | 0.034 | yes | total distance py/R = 0.709960 |
| 10,000 | pymatchit-causal | subclass | 0.052 | 0.048 | 10,000 | 0.048 | yes | weights differ (max 3.3, 7185 units) |
| 10,000 | pymatchit-causal | cem | 1.345 | 1.285 | 7,337 | 0.143 | yes | same weights up to a constant per group |
| 10,000 | cohortmatch | nearest | 0.312 | 0.307 | 5,630 | 0.108 | no | weights differ (max 1, 1228 units) |
| 10,000 | cohortmatch | nearest_caliper | 0.399 | 0.389 | 5,214 | 0.042 | no | weights differ (max 1, 1646 units) |
| 10,000 | cohortmatch | nearest_ratio2 | 0.418 | 0.404 | 8,445 | 0.347 | no | weights differ (max 1, 234 units) |
| 10,000 | cohortmatch | nearest_replace | 0.247 | 0.242 | 4,683 | 0.042 | no | weights differ (max 2.7, 2725 units) |
| 10,000 | cohortmatch | nearest_exact | 0.578 | 0.566 | 5,630 | 0.094 | no | weights differ (max 1, 368 units) |
| 10,000 | cohortmatch | nearest_mahal | 1.177 | 1.178 | 5,630 | 0.206 | no | weights differ (max 1, 198 units) |
| 10,000 | cohortmatch | optimal | 17.005 | 16.424 | 5,630 | 0.111 | no | matched py/R = 5630/5630 |
| 10,000 | cohortmatch | subclass | 0.107 | 0.090 | 10,000 | 0.048 | yes | weights differ (max 2.6, 7185 units) |
| 10,000 | cohortmatch | cem | 0.152 | 0.133 | 7,337 | 0.143 | yes | identical weights |
| 10,000 | psmpy | nearest | 129.474 |  | 5,630 | 0.097 | no | weights differ (max 1, 1556 units) |
| 10,000 | psmpy | nearest_replace | 2.240 | 2.221 | 4,700 | 0.039 | no | weights differ (max 7, 2912 units) |
| 10,000 | pysmatch | nearest | 0.745 | 0.708 | 5,630 | 0.085 | no | weights differ (max 1, 1874 units) |
| 10,000 | pysmatch | nearest_replace | 0.658 | 0.650 | 4,709 | 0.183 | no | weights differ (max 8, 3083 units) |
| 10,000 | causalml | nearest | 1.298 | 1.256 | 5,630 | 0.110 | no | weights differ (max 1, 1236 units) |
| 10,000 | causalml | nearest_ratio2 | 1.506 | 1.491 | 8,445 | 0.345 | no | weights differ (max 1, 270 units) |
| 10,000 | causalml | nearest_replace | 0.082 | 0.032 | 4,698 | 0.190 | no | weights differ (max 7, 2721 units) |
| 10,000 | match-stream | nearest | 2.336 | 0.261 | 5,630 | 0.111 | yes | identical weights |
| 10,000 | match-stream | nearest_caliper | 2.285 | 0.263 | 5,190 | 0.038 | yes | identical weights |
| 10,000 | match-stream | nearest_ratio2 | 2.295 | 0.264 | 8,445 | 0.349 | yes | identical weights |
| 10,000 | match-stream | nearest_replace | 2.321 | 0.264 | 4,696 | 0.032 | yes | identical weights |
| 10,000 | match-stream | nearest_exact | 2.363 | 0.264 | 5,630 | 0.094 | yes | identical weights |
| 10,000 | match-stream | nearest_mahal | 0.412 | 0.085 | 5,630 | 0.198 | yes | identical weights |
| 10,000 | match-stream | cem | 0.016 | 0.008 | 7,337 | 0.143 | yes | identical weights |
| 100,000 | fastmatchit | nearest | 0.460 | 0.149 | 55,558 | 0.067 | yes | identical weights |
| 100,000 | fastmatchit | nearest_caliper | 0.430 | 0.139 | 52,314 | 0.012 | yes | identical weights |
| 100,000 | fastmatchit | nearest_ratio2 | 0.445 | 0.148 | 83,337 | 0.298 | yes | identical weights |
| 100,000 | fastmatchit | nearest_replace | 0.475 | 0.145 | 46,537 | 0.011 | yes | identical weights |
| 100,000 | fastmatchit | nearest_exact | 0.458 | 0.160 | 55,558 | 0.078 | yes | identical weights |
| 100,000 | fastmatchit | nearest_mahal | 1.342 | 0.937 | 55,558 | 0.119 | yes | identical weights |
| 100,000 | fastmatchit | optimal | 0.551 | 0.268 | 55,558 | 0.067 |  | no R result |
| 100,000 | fastmatchit | full | 0.799 | 0.394 | 100,000 | 0.014 |  | no R result |
| 100,000 | fastmatchit | subclass | 0.176 | 0.115 | 100,000 | 0.043 | yes | identical weights |
| 100,000 | fastmatchit | cem | 0.049 | 0.048 | 94,797 | 0.166 | yes | identical weights |
| 100,000 | pymatchit-causal | nearest | 169.425 |  | 55,558 | 0.067 | yes | identical weights |
| 100,000 | pymatchit-causal | nearest_caliper | 142.316 |  | 52,314 | 0.012 | yes | identical weights |
| 100,000 | pymatchit-causal | nearest_ratio2 | 407.356 |  | 83,337 | 0.298 | yes | same weights up to a constant per group |
| 100,000 | pymatchit-causal | nearest_replace | 1.875 | 1.731 | 46,537 | 0.011 | yes | same weights up to a constant per group |
| 100,000 | pymatchit-causal | nearest_exact | 26.275 | 25.159 | 55,558 | 0.078 | yes | identical weights |
| 100,000 | pymatchit-causal | nearest_mahal | out of memory (failed allocation) |  |  |  |  |  |
| 100,000 | pymatchit-causal | optimal | timeout |  |  |  |  |  |
| 100,000 | pymatchit-causal | full | out of memory (failed allocation) |  |  |  |  |  |
| 100,000 | pymatchit-causal | subclass | 0.221 | 0.222 | 100,000 | 0.043 | yes | weights differ (max 2.9, 72221 units) |
| 100,000 | pymatchit-causal | cem | 3.107 | 3.066 | 94,797 | 0.166 | yes | same weights up to a constant per group |
| 100,000 | cohortmatch | nearest | declined by the package (memory limit) |  |  |  |  |  |
| 100,000 | cohortmatch | nearest_caliper | 1.059 | 1.081 | 52,748 | 0.019 | no | weights differ (max 1, 19830 units) |
| 100,000 | cohortmatch | nearest_ratio2 | declined by the package (memory limit) |  |  |  |  |  |
| 100,000 | cohortmatch | nearest_replace | declined by the package (memory limit) |  |  |  |  |  |
| 100,000 | cohortmatch | nearest_exact | declined by the package (memory limit) |  |  |  |  |  |
| 100,000 | cohortmatch | nearest_mahal | 7.675 | 7.875 | 55,558 | 0.124 | no | weights differ (max 1, 1392 units) |
| 100,000 | cohortmatch | optimal | declined by the package (memory limit) |  |  |  |  |  |
| 100,000 | cohortmatch | subclass | 0.536 | 0.426 | 100,000 | 0.043 | yes | weights differ (max 2.2, 72221 units) |
| 100,000 | cohortmatch | cem | 1.045 | 1.051 | 94,797 | 0.166 | yes | identical weights |
| 100,000 | psmpy | nearest | out of memory (failed allocation) |  |  |  |  |  |
| 100,000 | psmpy | nearest_replace | out of memory (failed allocation) |  |  |  |  |  |
| 100,000 | pysmatch | nearest | 195.429 |  | 55,558 | 0.071 | no | weights differ (max 1, 19602 units) |
| 100,000 | pysmatch | nearest_replace | 183.535 |  | 46,472 | 0.158 | no | weights differ (max 13, 30670 units) |
| 100,000 | causalml | nearest | 51.784 | 52.467 | 55,558 | 0.067 | no | weights differ (max 1, 18978 units) |
| 100,000 | causalml | nearest_ratio2 | 40.345 | 40.480 | 83,337 | 0.299 | no | weights differ (max 1, 6592 units) |
| 100,000 | causalml | nearest_replace | 0.133 | 0.085 | 46,534 | 0.156 | no | weights differ (max 13, 30447 units) |
| 100,000 | match-stream | nearest | 2.405 | 0.403 | 55,558 | 0.067 | yes | identical weights |
| 100,000 | match-stream | nearest_caliper | 2.488 | 0.412 | 52,314 | 0.012 | yes | identical weights |
| 100,000 | match-stream | nearest_ratio2 | 2.487 | 0.409 | 83,337 | 0.298 | yes | identical weights |
| 100,000 | match-stream | nearest_replace | 2.466 | 0.400 | 46,537 | 0.011 | yes | identical weights |
| 100,000 | match-stream | nearest_exact | 2.402 | 0.421 | 55,558 | 0.078 | yes | identical weights |
| 100,000 | match-stream | nearest_mahal | 1.362 | 0.989 | 55,558 | 0.119 | yes | identical weights |
| 100,000 | match-stream | cem | 0.023 | 0.016 | 94,797 | 0.166 | yes | identical weights |
