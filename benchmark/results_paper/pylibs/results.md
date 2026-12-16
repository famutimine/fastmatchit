# Python matching libraries on the benchmark data

Versions: python 3.12.9, fastmatchit 0.1.5, pymatchit-causal 0.6.1, cohortmatch 0.1.0, psmpy 0.3.16, pysmatch 2.3.0, causalml 0.18.0
Machine: Windows-11-10.0.26300-SP0; date 2026-12-16 06:42

Seconds for one matching call including propensity score estimation (data loading excluded). Max |SMD|: largest absolute standardized mean difference over covariates after matching. vs R: agreement with R MatchIt on the same data and settings.

| n | library | method | seconds | matched | max abs SMD | same units as R | vs R MatchIt |
|---|---|---|---|---|---|---|---|
| 1,000 | fastmatchit | nearest | 0.005 | 576 | 0.148 | yes | identical weights |
| 1,000 | fastmatchit | nearest_caliper | 0.006 | 518 | 0.114 | yes | identical weights |
| 1,000 | fastmatchit | nearest_ratio2 | 0.005 | 864 | 0.353 | yes | identical weights |
| 1,000 | fastmatchit | nearest_replace | 0.005 | 480 | 0.150 | yes | identical weights |
| 1,000 | fastmatchit | nearest_exact | 0.006 | 576 | 0.119 | yes | identical weights |
| 1,000 | fastmatchit | nearest_mahal | 0.008 | 576 | 0.279 | yes | identical weights |
| 1,000 | fastmatchit | optimal | 0.007 | 576 | 0.126 | no | total distance py/R = 0.998662 |
| 1,000 | fastmatchit | full | 0.007 | 1,000 | 0.079 | yes | total distance py/R = 0.981952 |
| 1,000 | fastmatchit | subclass | 0.005 | 1,000 | 0.057 | yes | identical weights |
| 1,000 | fastmatchit | cem | 0.005 | 196 | 0.128 | yes | identical weights |
| 1,000 | pymatchit-causal | nearest | 0.182 | 576 | 0.148 | yes | identical weights |
| 1,000 | pymatchit-causal | nearest_caliper | 0.154 | 518 | 0.114 | yes | identical weights |
| 1,000 | pymatchit-causal | nearest_ratio2 | 0.188 | 864 | 0.353 | yes | same weights up to a constant per group |
| 1,000 | pymatchit-causal | nearest_replace | 0.071 | 480 | 0.150 | yes | same weights up to a constant per group |
| 1,000 | pymatchit-causal | nearest_exact | 0.198 | 576 | 0.119 | yes | identical weights |
| 1,000 | pymatchit-causal | nearest_mahal | 0.078 | 576 | 0.297 | no | weights differ (max 1, 18 units) |
| 1,000 | pymatchit-causal | optimal | 0.071 | 576 | 0.126 | no | total distance py/R = 0.998662 |
| 1,000 | pymatchit-causal | full | 0.086 | 1,000 | 0.079 | yes | total distance py/R = 0.981952 |
| 1,000 | pymatchit-causal | subclass | 0.048 | 1,000 | 0.057 | yes | same weights up to a constant per group |
| 1,000 | pymatchit-causal | cem | 0.323 | 196 | 0.128 | yes | same weights up to a constant per group |
| 1,000 | cohortmatch | nearest | 0.074 | 576 | 0.132 | no | weights differ (max 1, 64 units) |
| 1,000 | cohortmatch | nearest_caliper | 0.075 | 516 | 0.091 | no | weights differ (max 1, 102 units) |
| 1,000 | cohortmatch | nearest_ratio2 | 0.088 | 864 | 0.358 | no | weights differ (max 1, 10 units) |
| 1,000 | cohortmatch | nearest_replace | 0.079 | 478 | 0.150 | no | weights differ (max 1.3, 228 units) |
| 1,000 | cohortmatch | nearest_exact | 0.101 | 576 | 0.143 | no | weights differ (max 1, 24 units) |
| 1,000 | cohortmatch | nearest_mahal | 0.064 | 576 | 0.297 | no | weights differ (max 1, 18 units) |
| 1,000 | cohortmatch | optimal | 0.176 | 576 | 0.120 | no | matched py/R = 576/576 |
| 1,000 | cohortmatch | subclass | 0.110 | 1,000 | 0.099 | yes | weights differ (max 2.4, 712 units) |
| 1,000 | cohortmatch | cem | 0.116 | 196 | 0.128 | yes | identical weights |
| 1,000 | psmpy | nearest | 0.657 | 576 | 0.127 | no | weights differ (max 1, 162 units) |
| 1,000 | psmpy | nearest_replace | 0.107 | 481 | 0.175 | no | weights differ (max 5, 300 units) |
| 1,000 | pysmatch | nearest | 0.119 | 576 | 0.130 | no | weights differ (max 1, 192 units) |
| 1,000 | pysmatch | nearest_replace | 0.080 | 483 | 0.167 | no | weights differ (max 5, 315 units) |
| 1,000 | causalml | nearest | 0.226 | 576 | 0.116 | no | weights differ (max 1, 68 units) |
| 1,000 | causalml | nearest_ratio2 | 0.227 | 864 | 0.354 | no | weights differ (max 1, 6 units) |
| 1,000 | causalml | nearest_replace | 0.112 | 468 | 0.144 | no | weights differ (max 5, 230 units) |
| 10,000 | fastmatchit | nearest | 0.015 | 5,630 | 0.111 | yes | identical weights |
| 10,000 | fastmatchit | nearest_caliper | 0.014 | 5,190 | 0.038 | yes | identical weights |
| 10,000 | fastmatchit | nearest_ratio2 | 0.015 | 8,445 | 0.349 | yes | identical weights |
| 10,000 | fastmatchit | nearest_replace | 0.018 | 4,696 | 0.032 | yes | identical weights |
| 10,000 | fastmatchit | nearest_exact | 0.016 | 5,630 | 0.094 | yes | identical weights |
| 10,000 | fastmatchit | nearest_mahal | 0.271 | 5,630 | 0.198 | yes | identical weights |
| 10,000 | fastmatchit | optimal | 0.024 | 5,630 | 0.111 | no | total distance py/R = 0.999196 |
| 10,000 | fastmatchit | full | 0.029 | 10,000 | 0.034 | yes | total distance py/R = 0.709960 |
| 10,000 | fastmatchit | subclass | 0.012 | 10,000 | 0.047 | yes | identical weights |
| 10,000 | fastmatchit | cem | 0.009 | 7,337 | 0.143 | yes | identical weights |
| 10,000 | pymatchit-causal | nearest | 1.519 | 5,630 | 0.111 | yes | identical weights |
| 10,000 | pymatchit-causal | nearest_caliper | 1.262 | 5,190 | 0.038 | yes | identical weights |
| 10,000 | pymatchit-causal | nearest_ratio2 | 3.376 | 8,445 | 0.349 | yes | same weights up to a constant per group |
| 10,000 | pymatchit-causal | nearest_replace | 0.212 | 4,696 | 0.032 | yes | same weights up to a constant per group |
| 10,000 | pymatchit-causal | nearest_exact | 0.807 | 5,630 | 0.094 | yes | identical weights |
| 10,000 | pymatchit-causal | nearest_mahal | 2.094 | 5,630 | 0.206 | no | weights differ (max 1, 198 units) |
| 10,000 | pymatchit-causal | optimal | 5.070 | 5,630 | 0.111 | no | total distance py/R = 0.999196 |
| 10,000 | pymatchit-causal | full | 0.937 | 10,000 | 0.034 | yes | total distance py/R = 0.709960 |
| 10,000 | pymatchit-causal | subclass | 0.053 | 10,000 | 0.048 | yes | weights differ (max 3.3, 7185 units) |
| 10,000 | pymatchit-causal | cem | 1.362 | 7,337 | 0.143 | yes | same weights up to a constant per group |
| 10,000 | cohortmatch | nearest | 0.330 | 5,630 | 0.108 | no | weights differ (max 1, 1228 units) |
| 10,000 | cohortmatch | nearest_caliper | 0.458 | 5,214 | 0.042 | no | weights differ (max 1, 1646 units) |
| 10,000 | cohortmatch | nearest_ratio2 | 0.424 | 8,445 | 0.347 | no | weights differ (max 1, 234 units) |
| 10,000 | cohortmatch | nearest_replace | 0.248 | 4,683 | 0.042 | no | weights differ (max 2.7, 2725 units) |
| 10,000 | cohortmatch | nearest_exact | 0.584 | 5,630 | 0.094 | no | weights differ (max 1, 368 units) |
| 10,000 | cohortmatch | nearest_mahal | 1.803 | 5,630 | 0.206 | no | weights differ (max 1, 198 units) |
| 10,000 | cohortmatch | optimal | 18.398 | 5,630 | 0.111 | no | matched py/R = 5630/5630 |
| 10,000 | cohortmatch | subclass | 0.109 | 10,000 | 0.055 | yes | weights differ (max 2.7, 7185 units) |
| 10,000 | cohortmatch | cem | 0.175 | 7,337 | 0.143 | yes | identical weights |
| 10,000 | psmpy | nearest | 132.173 | 5,630 | 0.097 | no | weights differ (max 1, 1556 units) |
| 10,000 | psmpy | nearest_replace | 2.321 | 4,700 | 0.039 | no | weights differ (max 7, 2912 units) |
| 10,000 | pysmatch | nearest | 0.750 | 5,630 | 0.085 | no | weights differ (max 1, 1874 units) |
| 10,000 | pysmatch | nearest_replace | 0.798 | 4,709 | 0.183 | no | weights differ (max 8, 3083 units) |
| 10,000 | causalml | nearest | 1.397 | 5,630 | 0.110 | no | weights differ (max 1, 1236 units) |
| 10,000 | causalml | nearest_ratio2 | 1.591 | 8,445 | 0.345 | no | weights differ (max 1, 270 units) |
| 10,000 | causalml | nearest_replace | 0.080 | 4,698 | 0.190 | no | weights differ (max 7, 2721 units) |
| 100,000 | fastmatchit | nearest | 0.135 | 55,558 | 0.067 | yes | identical weights |
| 100,000 | fastmatchit | nearest_caliper | 0.129 | 52,314 | 0.012 | yes | identical weights |
| 100,000 | fastmatchit | nearest_ratio2 | 0.140 | 83,337 | 0.298 | yes | identical weights |
| 100,000 | fastmatchit | nearest_replace | 0.133 | 46,537 | 0.011 | yes | identical weights |
| 100,000 | fastmatchit | nearest_exact | 0.140 | 55,558 | 0.078 | yes | identical weights |
| 100,000 | fastmatchit | nearest_mahal | 1.588 | 55,558 | 0.119 | yes | identical weights |
| 100,000 | fastmatchit | optimal | 0.251 | 55,558 | 0.067 |  | no R result |
| 100,000 | fastmatchit | full | 0.373 | 100,000 | 0.014 |  | no R result |
| 100,000 | fastmatchit | subclass | 0.107 | 100,000 | 0.043 | yes | identical weights |
| 100,000 | fastmatchit | cem | 0.046 | 94,797 | 0.166 | yes | identical weights |
| 100,000 | pymatchit-causal | nearest | 154.836 | 55,558 | 0.067 | yes | identical weights |
| 100,000 | pymatchit-causal | nearest_caliper | 126.189 | 52,314 | 0.012 | yes | identical weights |
| 100,000 | pymatchit-causal | nearest_ratio2 | 373.608 | 83,337 | 0.298 | yes | same weights up to a constant per group |
| 100,000 | pymatchit-causal | nearest_replace | 2.210 | 46,537 | 0.011 | yes | same weights up to a constant per group |
| 100,000 | pymatchit-causal | nearest_exact | 25.138 | 55,558 | 0.078 | yes | identical weights |
| 100,000 | pymatchit-causal | nearest_mahal | out of memory numpy._core._exceptions._ArrayMemoryError: Unable to allocate 14.9 |  |  |  |  |
| 100,000 | pymatchit-causal | optimal | timeout |  |  |  |  |
| 100,000 | pymatchit-causal | full | out of memory numpy._core._exceptions._ArrayMemoryError: Unable to allocate 14.9 |  |  |  |  |
| 100,000 | pymatchit-causal | subclass | 0.307 | 100,000 | 0.043 | yes | weights differ (max 2.9, 72221 units) |
| 100,000 | pymatchit-causal | cem | 4.734 | 94,797 | 0.166 | yes | same weights up to a constant per group |
| 100,000 | cohortmatch | nearest | out of memory ValueError: Matching 27,779 x 72,221 units needs ~16.0 GB for the  |  |  |  |  |
| 100,000 | cohortmatch | nearest_caliper | 1.254 | 52,748 | 0.019 | no | weights differ (max 1, 19830 units) |
| 100,000 | cohortmatch | nearest_ratio2 | out of memory ValueError: Matching 27,779 x 72,221 units needs ~16.0 GB for the  |  |  |  |  |
| 100,000 | cohortmatch | nearest_replace | out of memory ValueError: Matching 27,779 x 72,221 units needs ~16.0 GB for the  |  |  |  |  |
| 100,000 | cohortmatch | nearest_exact | out of memory ValueError: Matching 27,779 x 72,221 units needs ~16.0 GB for the  |  |  |  |  |
| 100,000 | cohortmatch | nearest_mahal | 8.795 | 55,558 | 0.124 | no | weights differ (max 1, 1392 units) |
| 100,000 | cohortmatch | optimal | out of memory ValueError: Optimal matching on 27,779 x 72,221 units needs ~16.0  |  |  |  |  |
| 100,000 | cohortmatch | subclass | 0.422 | 100,000 | 0.044 | yes | weights differ (max 2.2, 72221 units) |
| 100,000 | cohortmatch | cem | 1.199 | 94,797 | 0.166 | yes | identical weights |
| 100,000 | psmpy | nearest | timeout |  |  |  |  |
| 100,000 | psmpy | nearest_replace | 696.279 | 46,595 | 0.021 | no | weights differ (max 9, 29072 units) |
| 100,000 | pysmatch | nearest | 167.507 | 55,558 | 0.071 | no | weights differ (max 1, 19602 units) |
| 100,000 | pysmatch | nearest_replace | 188.576 | 46,472 | 0.158 | no | weights differ (max 13, 30670 units) |
| 100,000 | causalml | nearest | 63.380 | 55,558 | 0.067 | no | weights differ (max 1, 18978 units) |
| 100,000 | causalml | nearest_ratio2 | 52.926 | 83,337 | 0.299 | no | weights differ (max 1, 6592 units) |
| 100,000 | causalml | nearest_replace | 0.173 | 46,534 | 0.156 | no | weights differ (max 13, 30447 units) |
| 1,000,000 | fastmatchit | nearest | 1.895 | 560,264 | 0.071 | yes | identical weights |
| 1,000,000 | fastmatchit | nearest_caliper | 1.888 | 525,854 | 0.013 | yes | identical weights |
| 1,000,000 | fastmatchit | nearest_ratio2 | 2.189 | 840,396 | 0.307 | yes | identical weights |
| 1,000,000 | fastmatchit | nearest_replace | 1.548 | 468,235 | 0.003 | yes | identical weights |
| 1,000,000 | fastmatchit | nearest_exact | 1.986 | 560,264 | 0.078 | yes | identical weights |
| 1,000,000 | fastmatchit | nearest_mahal | 54.593 | 560,264 | 0.101 |  | no R result |
| 1,000,000 | fastmatchit | optimal | 2.697 | 560,264 | 0.072 |  | no R result |
| 1,000,000 | fastmatchit | full | 7.325 | 1,000,000 | 0.004 |  | no R result |
| 1,000,000 | fastmatchit | subclass | 1.416 | 1,000,000 | 0.046 | yes | identical weights |
| 1,000,000 | fastmatchit | cem | 0.481 | 993,566 | 0.181 | yes | identical weights |
| 1,000,000 | pymatchit-causal | nearest | out of memory numpy._core._exceptions._ArrayMemoryError: Unable to allocate 1.47 |  |  |  |  |
| 1,000,000 | pymatchit-causal | nearest_caliper | out of memory numpy._core._exceptions._ArrayMemoryError: Unable to allocate 1.47 |  |  |  |  |
| 1,000,000 | pymatchit-causal | nearest_ratio2 | out of memory numpy._core._exceptions._ArrayMemoryError: Unable to allocate 1.47 |  |  |  |  |
| 1,000,000 | pymatchit-causal | nearest_replace | 22.594 | 468,235 | 0.003 | yes | same weights up to a constant per group |
| 1,000,000 | pymatchit-causal | nearest_exact | out of memory numpy._core._exceptions._ArrayMemoryError: Unable to allocate 265. |  |  |  |  |
| 1,000,000 | pymatchit-causal | nearest_mahal | not run (failed at smaller n) |  |  |  |  |
| 1,000,000 | pymatchit-causal | optimal | not run (failed at smaller n) |  |  |  |  |
| 1,000,000 | pymatchit-causal | full | not run (failed at smaller n) |  |  |  |  |
| 1,000,000 | pymatchit-causal | subclass | 3.285 | 1,000,000 | 0.046 | yes | weights differ (max 2.9, 719868 units) |
| 1,000,000 | pymatchit-causal | cem | 10.936 | 993,566 | 0.181 | yes | same weights up to a constant per group |
| 1,000,000 | cohortmatch | nearest | not run (failed at smaller n) |  |  |  |  |
| 1,000,000 | cohortmatch | nearest_caliper | 44.288 | 530,622 | 0.017 | no | weights differ (max 1, 225412 units) |
| 1,000,000 | cohortmatch | nearest_ratio2 | not run (failed at smaller n) |  |  |  |  |
| 1,000,000 | cohortmatch | nearest_replace | not run (failed at smaller n) |  |  |  |  |
| 1,000,000 | cohortmatch | nearest_exact | not run (failed at smaller n) |  |  |  |  |
| 1,000,000 | cohortmatch | nearest_mahal | 374.857 | 560,264 | 0.103 |  | no R result |
| 1,000,000 | cohortmatch | optimal | not run (failed at smaller n) |  |  |  |  |
| 1,000,000 | cohortmatch | subclass | 5.031 | 1,000,000 | 0.046 | yes | weights differ (max 2.3, 719868 units) |
| 1,000,000 | cohortmatch | cem | 16.026 | 993,566 | 0.181 | yes | identical weights |
| 1,000,000 | psmpy | nearest | not run (failed at smaller n) |  |  |  |  |
| 1,000,000 | psmpy | nearest_replace | out of memory numpy._core._exceptions._ArrayMemoryError: Unable to allocate 1.47 |  |  |  |  |
| 1,000,000 | pysmatch | nearest | out of memory MemoryError |  |  |  |  |
| 1,000,000 | pysmatch | nearest_replace | out of memory MemoryError |  |  |  |  |
| 1,000,000 | causalml | nearest | timeout |  |  |  |  |
| 1,000,000 | causalml | nearest_ratio2 | timeout |  |  |  |  |
| 1,000,000 | causalml | nearest_replace | 0.953 | 468,320 | 0.157 | no | weights differ (max 23, 308641 units) |
