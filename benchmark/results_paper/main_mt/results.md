# fastmatchit vs R MatchIt: speed and agreement

Machine: AMD Ryzen 5 5600G with Radeon Graphics, 12 logical cores, 17.0 GB RAM; Windows-11-10.0.26300-SP0
Software: fastmatchit 0.1.6, Python 3.12.9, numba 0.68.1; R version 4.6.1 (2026-06-24 ucrt), MatchIt 4.8.2, optmatch 0.10.8
Date: 2026-12-19 13:27. Threads requested: default (all logical CPUs).
Protocol: 3 fresh processes per cell and package (R: 1 above n = 100,000); per process one first call and 2 steady-state calls (R above that size: first call only); calls under 0.1 s batched; randomized method order and package order.

Seconds per call (median). 'first' = first call in a fresh process; 'steady' = later calls in the same process. cpu/wall = CPU time over wall time of the first call. Speedups use first calls (R above 100,000 units has first calls only).

| n | method | py first | py steady | py cpu/wall | R first | R steady | R source | speedup (first) | agreement |
|---|---|---|---|---|---|---|---|---|---|
| 1,000 | summary | 0.032 | 0.007 | 0.98 | 0.020 | 0.009 | reused: run of 2026-12-19 11:33 for n > 0 | 0.6x | identical weights |
| 1,000 | optimal_exact_blk | 0.328 | 0.021 | 0.80 | 6.200 | 5.695 | reused: run of 2026-12-19 11:33 for n > 0 | 18.9x | total distance py/R = 1.000000 |
| 1,000 | optimal | 0.329 | 0.009 | 0.90 | 0.610 | 0.105 | reused: run of 2026-12-19 11:33 for n > 0 | 1.9x | total distance py/R = 0.998662 |
| 1,000 | nearest_caliper | 0.290 | 0.005 | 0.86 | 0.110 | 0.007 | reused: run of 2026-12-19 11:33 for n > 0 | 0.4x | identical weights |
| 1,000 | nearest_ratio2 | 0.291 | 0.006 | 0.91 | 0.110 | 0.009 | reused: run of 2026-12-19 11:33 for n > 0 | 0.4x | identical weights |
| 1,000 | nearest | 0.286 | 0.006 | 0.85 | 0.110 | 0.007 | reused: run of 2026-12-19 11:33 for n > 0 | 0.4x | identical weights |
| 1,000 | subclass | 0.068 | 0.007 | 0.88 | 0.110 | 0.007 | reused: run of 2026-12-19 11:33 for n > 0 | 1.6x | identical weights |
| 1,000 | full_caliper | 0.371 | 0.010 | 0.89 | 0.670 | 0.160 | reused: run of 2026-12-19 11:33 for n > 0 | 1.8x | total distance py/R = 0.962696 |
| 1,000 | quick | 0.271 | 0.005 | 0.75 | 0.120 | 0.009 | reused: run of 2026-12-19 11:33 for n > 0 | 0.4x | identical weights |
| 1,000 | full_exact_blk | 0.456 | 0.102 | 0.89 | 6.280 | 5.585 | reused: run of 2026-12-19 11:33 for n > 0 | 13.8x | total distance py/R = 0.999989 |
| 1,000 | nearest_replace | 0.312 | 0.006 | 1.08 | 0.110 | 0.007 | reused: run of 2026-12-19 11:33 for n > 0 | 0.4x | identical weights |
| 1,000 | nearest_mahal | 0.272 | 0.008 | 0.86 | 0.110 | 0.010 | reused: run of 2026-12-19 11:33 for n > 0 | 0.4x | identical weights |
| 1,000 | nearest_mahal_exact_blk | 0.291 | 0.005 | 0.87 | 0.220 | 0.020 | reused: run of 2026-12-19 11:33 for n > 0 | 0.8x | identical weights |
| 1,000 | full | 0.339 | 0.008 | 0.88 | 2.020 | 1.505 | reused: run of 2026-12-19 11:33 for n > 0 | 6.0x | total distance py/R = 0.981952 |
| 1,000 | nearest_exact | 0.330 | 0.007 | 0.89 | 0.120 | 0.009 | reused: run of 2026-12-19 11:33 for n > 0 | 0.4x | identical weights |
| 1,000 | cem | 0.008 | 0.006 | 1.87 | 0.130 | 0.007 | reused: run of 2026-12-19 11:33 for n > 0 | 15.5x | identical weights |
| 10,000 | nearest_mahal_exact_blk | 0.294 | 0.019 | 0.83 | 0.140 | 0.032 | reused: run of 2026-12-19 11:33 for n > 0 | 0.5x | identical weights |
| 10,000 | full | 0.403 | 0.033 | 0.90 | 141.6 | 142.0 | reused: run of 2026-12-19 11:33 for n > 0 | 351.6x | total distance py/R = 0.709960 |
| 10,000 | nearest_caliper | 0.293 | 0.017 | 0.87 | 0.140 | 0.034 | reused: run of 2026-12-19 11:33 for n > 0 | 0.5x | identical weights |
| 10,000 | summary | 0.057 | 0.036 | 0.96 | 0.060 | 0.066 | reused: run of 2026-12-19 11:33 for n > 0 | 1.1x | identical weights |
| 10,000 | full_caliper | 0.375 | 0.038 | 0.86 | 11.0 | 10.0 | reused: run of 2026-12-19 11:33 for n > 0 | 29.2x | total distance py/R = 0.606015 |
| 10,000 | full_exact_blk | 0.492 | 0.147 | 0.92 | 18.1 | 17.5 | reused: run of 2026-12-19 11:33 for n > 0 | 36.8x | total distance py/R = 0.999869 |
| 10,000 | optimal_exact_blk | 0.316 | 0.048 | 0.94 | 15.4 | 14.5 | reused: run of 2026-12-19 11:33 for n > 0 | 48.7x | total distance py/R = 0.999834 |
| 10,000 | nearest_mahal | 0.651 | 0.310 | 0.96 | 0.600 | 0.490 | reused: run of 2026-12-19 11:33 for n > 0 | 0.9x | identical weights |
| 10,000 | cem | 0.012 | 0.009 | 1.07 | 0.120 | 0.018 | reused: run of 2026-12-19 11:33 for n > 0 | 9.8x | identical weights |
| 10,000 | optimal | 0.320 | 0.027 | 0.83 | 6.310 | 5.560 | reused: run of 2026-12-19 11:33 for n > 0 | 19.7x | total distance py/R = 0.999196 |
| 10,000 | nearest_exact | 0.302 | 0.018 | 0.93 | 0.140 | 0.043 | reused: run of 2026-12-19 11:33 for n > 0 | 0.5x | identical weights |
| 10,000 | quick | 0.289 | 0.017 | 0.70 | 0.190 | 0.055 | reused: run of 2026-12-19 11:33 for n > 0 | 0.7x | identical weights |
| 10,000 | nearest_replace | 0.347 | 0.019 | 1.08 | 0.140 | 0.032 | reused: run of 2026-12-19 11:33 for n > 0 | 0.4x | identical weights |
| 10,000 | subclass | 0.081 | 0.015 | 0.58 | 0.140 | 0.036 | reused: run of 2026-12-19 11:33 for n > 0 | 1.7x | identical weights |
| 10,000 | nearest | 0.303 | 0.018 | 0.93 | 0.140 | 0.034 | reused: run of 2026-12-19 11:33 for n > 0 | 0.5x | identical weights |
| 10,000 | nearest_ratio2 | 0.311 | 0.017 | 0.84 | 0.180 | 0.063 | reused: run of 2026-12-19 11:33 for n > 0 | 0.6x | identical weights |
| 100,000 | optimal | 0.512 | 0.235 | 0.91 | out of memory Execution halted |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 100,000 | optimal_exact_blk | 0.548 | 0.307 | 0.95 | out of memory Execution halted |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 100,000 | nearest_replace | 0.411 | 0.152 | 1.04 | 0.500 | 0.430 | reused: run of 2026-12-19 11:33 for n > 0 | 1.2x | identical weights |
| 100,000 | full_exact_blk | 0.823 | 0.437 | 0.96 | out of memory Execution halted |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 100,000 | nearest_mahal_exact_blk | 1.064 | 0.780 | 1.42 | 0.820 | 0.675 | reused: run of 2026-12-19 11:33 for n > 0 | 0.8x | identical weights |
| 100,000 | subclass | 0.165 | 0.131 | 0.95 | 0.580 | 0.440 | reused: run of 2026-12-19 11:33 for n > 0 | 3.5x | identical weights |
| 100,000 | quick | 0.525 | 0.181 | 0.83 | 0.910 | 0.715 | reused: run of 2026-12-19 11:33 for n > 0 | 1.7x | identical weights |
| 100,000 | nearest_caliper | 0.402 | 0.157 | 0.97 | 0.540 | 0.420 | reused: run of 2026-12-19 11:33 for n > 0 | 1.3x | identical weights |
| 100,000 | nearest_exact | 0.466 | 0.169 | 0.95 | 1.230 | 1.105 | reused: run of 2026-12-19 11:33 for n > 0 | 2.6x | identical weights |
| 100,000 | cem | 0.069 | 0.052 | 0.90 | 0.270 | 0.120 | reused: run of 2026-12-19 11:33 for n > 0 | 3.9x | identical weights |
| 100,000 | nearest_mahal | 1.811 | 1.307 | 5.45 | 39.8 | 41.5 | reused: run of 2026-12-19 11:33 for n > 0 | 22.0x | identical weights |
| 100,000 | nearest_ratio2 | 0.483 | 0.172 | 0.94 | 5.510 | 5.360 | reused: run of 2026-12-19 11:33 for n > 0 | 11.4x | identical weights |
| 100,000 | full_caliper | 0.819 | 0.536 | 0.97 | out of memory Execution halted |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 100,000 | full | 0.766 | 0.459 | 0.90 | out of memory Execution halted |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 100,000 | summary | 0.482 | 0.411 | 0.97 | 0.640 | 0.625 | reused: run of 2026-12-19 11:33 for n > 0 | 1.3x | identical weights |
| 100,000 | nearest | 0.425 | 0.151 | 0.92 | 0.680 | 0.515 | reused: run of 2026-12-19 11:33 for n > 0 | 1.6x | identical weights |
| 500,000 | nearest_mahal_exact_blk | 3.005 | 2.745 | 2.39 | error Execution halted |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 500,000 | cem | 0.295 | 0.286 | 1.01 | 0.720 |  | reused: run of 2026-12-19 11:33 for n > 0 | 2.4x |  |
| 500,000 | nearest_replace | 1.156 | 0.879 | 1.37 | 1.900 |  | reused: run of 2026-12-19 11:33 for n > 0 | 1.6x |  |
| 500,000 | subclass | 0.831 | 0.802 | 1.02 | 2.150 |  | reused: run of 2026-12-19 11:33 for n > 0 | 2.6x |  |
| 500,000 | optimal_exact_blk | 1.900 | 1.459 | 0.99 | not run (failed at smaller n) |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 500,000 | nearest_caliper | 1.311 | 0.972 | 1.04 | 3.040 |  | reused: run of 2026-12-19 11:33 for n > 0 | 2.3x |  |
| 500,000 | nearest_mahal | 25.7 | 23.9 | 4.48 | timeout |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 500,000 | summary | 2.668 | 2.565 | 0.98 | 3.170 |  | reused: run of 2026-12-19 11:33 for n > 0 | 1.2x |  |
| 500,000 | full_exact_blk | 2.389 | 1.733 | 1.00 | not run (failed at smaller n) |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 500,000 | nearest_exact | 1.334 | 1.012 | 1.00 | 24.2 |  | reused: run of 2026-12-19 11:33 for n > 0 | 18.1x |  |
| 500,000 | nearest_ratio2 | 1.394 | 1.053 | 1.01 | 236.2 |  | reused: run of 2026-12-19 11:33 for n > 0 | 169.4x |  |
| 500,000 | full | 3.725 | 3.303 | 1.00 | not run (failed at smaller n) |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 500,000 | nearest | 1.282 | 0.929 | 1.00 | 11.8 |  | reused: run of 2026-12-19 11:33 for n > 0 | 9.2x |  |
| 500,000 | full_caliper | 3.907 | 3.346 | 1.00 | not run (failed at smaller n) |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 500,000 | quick | 1.219 | 0.912 | 1.02 | 4.310 |  | reused: run of 2026-12-19 11:33 for n > 0 | 3.5x |  |
| 500,000 | optimal | 1.818 | 1.334 | 1.00 | not run (failed at smaller n) |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 1,000,000 | subclass | 1.505 | 1.488 | 1.09 | 4.180 |  | reused: run of 2026-12-19 11:33 for n > 0 | 2.8x |  |
| 1,000,000 | nearest_caliper | 2.136 | 1.931 | 1.07 | 8.730 |  | reused: run of 2026-12-19 11:33 for n > 0 | 4.1x |  |
| 1,000,000 | nearest_exact | 2.227 | 1.996 | 1.04 | 205.1 |  | reused: run of 2026-12-19 11:33 for n > 0 | 92.1x |  |
| 1,000,000 | quick | 2.378 | 2.136 | 1.02 | 9.730 |  | reused: run of 2026-12-19 11:33 for n > 0 | 4.1x |  |
| 1,000,000 | nearest_mahal_exact_blk | 5.520 | 4.784 | 3.38 | not run (failed at smaller n) |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 1,000,000 | full | 8.021 | 7.533 | 1.01 | not run (failed at smaller n) |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 1,000,000 | nearest_replace | 1.846 | 1.603 | 1.36 | 3.780 |  | reused: run of 2026-12-19 11:33 for n > 0 | 2.0x |  |
| 1,000,000 | cem | 0.492 | 0.508 | 1.02 | 1.330 |  | reused: run of 2026-12-19 11:33 for n > 0 | 2.7x |  |
| 1,000,000 | optimal_exact_blk | 3.092 | 2.812 | 1.02 | not run (failed at smaller n) |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 1,000,000 | nearest_mahal | 55.2 | 55.6 | 4.41 | not run (failed at smaller n) |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 1,000,000 | nearest_ratio2 | 2.440 | 2.202 | 1.05 | 675.0 |  | reused: run of 2026-12-19 11:33 for n > 0 | 276.6x |  |
| 1,000,000 | summary | 5.188 | 5.168 | 0.99 | 6.550 |  | reused: run of 2026-12-19 11:33 for n > 0 | 1.3x |  |
| 1,000,000 | optimal | 3.034 | 2.731 | 1.03 | not run (failed at smaller n) |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 1,000,000 | full_caliper | 8.136 | 7.640 | 1.01 | not run (failed at smaller n) |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 1,000,000 | full_exact_blk | 3.759 | 3.378 | 1.01 | not run (failed at smaller n) |  | reused: run of 2026-12-19 11:33 for n > 0 |  |  |
| 1,000,000 | nearest | 2.174 | 1.913 | 1.06 | 42.3 |  | reused: run of 2026-12-19 11:33 for n > 0 | 19.4x |  |
