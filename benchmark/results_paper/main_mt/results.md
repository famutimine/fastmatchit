# fastmatchit vs R MatchIt: speed and agreement

Machine: AMD Ryzen 5 5600G with Radeon Graphics, 12 logical cores, 17.0 GB RAM; Windows-11-10.0.26300-SP0
Software: fastmatchit 0.1.8, Python 3.12.9, numba 0.68.1; R version 4.6.1 (2026-06-24 ucrt), MatchIt 4.8.2, optmatch 0.10.8
Date: 2026-12-20 21:49. Threads requested: default (all logical CPUs).
Protocol: 3 fresh processes per cell and package (R: 1 above n = 100,000); per process one first call and 2 steady-state calls (R above that size: first call only); calls under 0.1 s batched; randomized method order and package order.

Seconds per call (median). 'first' = first call in a fresh process; 'steady' = later calls in the same process. cpu/wall = CPU time over wall time of the first call. Speedups use first calls (R above 100,000 units has first calls only).

| n | method | py first | py steady | py cpu/wall | R first | R steady | R source | speedup (first) | agreement |
|---|---|---|---|---|---|---|---|---|---|
| 1,000 | summary | 0.030 | 0.007 | 1.05 | 0.020 | 0.009 | reused: 2026-12-19 11:33 | 0.7x | identical weights |
| 1,000 | optimal_exact_blk | 0.358 | 0.020 | 0.83 | 6.200 | 5.695 | reused: 2026-12-19 11:33 | 17.3x | total distance py/R = 1.000000 |
| 1,000 | optimal | 0.298 | 0.007 | 0.89 | 0.610 | 0.105 | reused: 2026-12-19 11:33 | 2.0x | total distance py/R = 0.998662 |
| 1,000 | nearest_caliper | 0.280 | 0.005 | 0.85 | 0.110 | 0.007 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | nearest_ratio2 | 0.257 | 0.005 | 0.79 | 0.110 | 0.009 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | nearest | 0.271 | 0.006 | 0.82 | 0.110 | 0.006 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | subclass | 0.055 | 0.005 | 0.60 | 0.110 | 0.007 | reused: 2026-12-19 11:33 | 2.0x | identical weights |
| 1,000 | full_caliper | 0.327 | 0.008 | 0.96 | 0.670 | 0.160 | reused: 2026-12-19 11:33 | 2.0x | total distance py/R = 0.962696 |
| 1,000 | quick | 0.267 | 0.005 | 0.83 | 0.120 | 0.009 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | full_exact_blk | 0.462 | 0.103 | 0.91 | 6.280 | 5.585 | reused: 2026-12-19 11:33 | 13.6x | total distance py/R = 0.999989 |
| 1,000 | nearest_replace | 0.295 | 0.006 | 1.11 | 0.110 | 0.007 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | nearest_mahal | 0.265 | 0.008 | 0.94 | 0.110 | 0.010 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | nearest_mahal_exact_blk | 0.269 | 0.005 | 0.89 | 0.220 | 0.020 | reused: 2026-12-19 11:33 | 0.8x | identical weights |
| 1,000 | full | 0.333 | 0.008 | 0.84 | 2.020 | 1.505 | reused: 2026-12-19 11:33 | 6.1x | total distance py/R = 0.981952 |
| 1,000 | nearest_exact | 0.267 | 0.006 | 0.84 | 0.120 | 0.009 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | cem | 0.007 | 0.005 | 1.99 | 0.130 | 0.007 | reused: 2026-12-19 11:33 | 17.4x | identical weights |
| 10,000 | nearest_mahal_exact_blk | 0.278 | 0.017 | 0.86 | 0.140 | 0.032 | reused: 2026-12-19 11:33 | 0.5x | identical weights |
| 10,000 | full | 0.360 | 0.033 | 0.91 | 141.6 | 142.0 | reused: 2026-12-19 11:33 | 393.0x | total distance py/R = 0.709960 |
| 10,000 | nearest_caliper | 0.293 | 0.016 | 0.91 | 0.140 | 0.034 | reused: 2026-12-19 11:33 | 0.5x | identical weights |
| 10,000 | summary | 0.058 | 0.034 | 1.08 | 0.060 | 0.066 | reused: 2026-12-19 11:33 | 1.0x | identical weights |
| 10,000 | full_caliper | 0.416 | 0.035 | 0.82 | 11.0 | 10.0 | reused: 2026-12-19 11:33 | 26.3x | total distance py/R = 0.606015 |
| 10,000 | full_exact_blk | 0.473 | 0.140 | 0.86 | 18.1 | 17.5 | reused: 2026-12-19 11:33 | 38.4x | total distance py/R = 0.999869 |
| 10,000 | optimal_exact_blk | 0.320 | 0.047 | 0.79 | 15.4 | 14.5 | reused: 2026-12-19 11:33 | 48.2x | total distance py/R = 0.999834 |
| 10,000 | nearest_mahal | 0.538 | 0.295 | 0.90 | 0.600 | 0.490 | reused: 2026-12-19 11:33 | 1.1x | identical weights |
| 10,000 | cem | 0.011 | 0.009 | 0.00 | 0.120 | 0.018 | reused: 2026-12-19 11:33 | 10.7x | identical weights |
| 10,000 | optimal | 0.301 | 0.025 | 0.88 | 6.310 | 5.560 | reused: 2026-12-19 11:33 | 21.0x | total distance py/R = 0.999196 |
| 10,000 | nearest_exact | 0.307 | 0.017 | 0.81 | 0.140 | 0.043 | reused: 2026-12-19 11:33 | 0.5x | identical weights |
| 10,000 | quick | 0.339 | 0.016 | 0.83 | 0.190 | 0.055 | reused: 2026-12-19 11:33 | 0.6x | identical weights |
| 10,000 | nearest_replace | 0.369 | 0.018 | 1.08 | 0.140 | 0.032 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 10,000 | subclass | 0.069 | 0.014 | 0.97 | 0.140 | 0.036 | reused: 2026-12-19 11:33 | 2.0x | identical weights |
| 10,000 | nearest | 0.285 | 0.016 | 0.84 | 0.140 | 0.034 | reused: 2026-12-19 11:33 | 0.5x | identical weights |
| 10,000 | nearest_ratio2 | 0.277 | 0.016 | 0.86 | 0.180 | 0.063 | reused: 2026-12-19 11:33 | 0.7x | identical weights |
| 100,000 | optimal | 0.503 | 0.259 | 0.96 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | optimal_exact_blk | 0.536 | 0.274 | 0.87 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | nearest_replace | 0.447 | 0.144 | 1.03 | 0.500 | 0.430 | reused: 2026-12-19 11:33 | 1.1x | identical weights |
| 100,000 | full_exact_blk | 0.708 | 0.383 | 0.91 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | nearest_mahal_exact_blk | 0.961 | 0.725 | 1.33 | 0.820 | 0.675 | reused: 2026-12-19 11:33 | 0.9x | identical weights |
| 100,000 | subclass | 0.164 | 0.123 | 0.95 | 0.580 | 0.440 | reused: 2026-12-19 11:33 | 3.5x | identical weights |
| 100,000 | quick | 0.404 | 0.154 | 0.87 | 0.910 | 0.715 | reused: 2026-12-19 11:33 | 2.3x | identical weights |
| 100,000 | nearest_caliper | 0.439 | 0.160 | 0.82 | 0.540 | 0.420 | reused: 2026-12-19 11:33 | 1.2x | identical weights |
| 100,000 | nearest_exact | 0.419 | 0.165 | 0.88 | 1.230 | 1.105 | reused: 2026-12-19 11:33 | 2.9x | identical weights |
| 100,000 | cem | 0.048 | 0.049 | 0.98 | 0.270 | 0.120 | reused: 2026-12-19 11:33 | 5.6x | identical weights |
| 100,000 | nearest_mahal | 1.234 | 0.968 | 3.89 | 39.8 | 41.5 | reused: 2026-12-19 11:33 | 32.3x | identical weights |
| 100,000 | nearest_ratio2 | 0.401 | 0.145 | 0.87 | 5.510 | 5.360 | reused: 2026-12-19 11:33 | 13.7x | identical weights |
| 100,000 | full_caliper | 0.673 | 0.369 | 0.92 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | full | 0.697 | 0.374 | 0.95 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | summary | 0.400 | 0.384 | 1.00 | 0.640 | 0.625 | reused: 2026-12-19 11:33 | 1.6x | identical weights |
| 100,000 | nearest | 0.391 | 0.145 | 0.96 | 0.680 | 0.515 | reused: 2026-12-19 11:33 | 1.7x | identical weights |
| 500,000 | nearest_mahal_exact_blk | 2.671 | 2.343 | 2.33 | 12.6 |  | follow-up run (2026-12-19) | 4.7x | identical weights |
| 500,000 | cem | 0.246 | 0.250 | 0.95 | 0.720 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.9x | identical weights |
| 500,000 | nearest_replace | 1.036 | 0.781 | 1.33 | 1.900 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 1.8x | identical weights |
| 500,000 | subclass | 0.735 | 0.728 | 1.07 | 2.150 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.9x | identical weights |
| 500,000 | optimal_exact_blk | 1.754 | 1.347 | 1.02 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 500,000 | nearest_caliper | 1.170 | 0.901 | 1.00 | 3.040 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.6x | identical weights |
| 500,000 | nearest_mahal | 17.7 | 17.2 | 5.60 | timeout |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 500,000 | summary | 2.420 | 2.339 | 1.00 | 3.170 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 1.3x | identical weights |
| 500,000 | full_exact_blk | 2.065 | 1.607 | 1.01 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 500,000 | nearest_exact | 1.226 | 0.948 | 0.99 | 24.2 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 19.7x | identical weights |
| 500,000 | nearest_ratio2 | 1.390 | 1.028 | 0.99 | 236.2 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 170.0x | identical weights |
| 500,000 | full | 3.740 | 3.205 | 1.00 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 500,000 | nearest | 1.162 | 0.903 | 1.00 | 11.8 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 10.1x | identical weights |
| 500,000 | full_caliper | 3.851 | 3.331 | 0.99 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 500,000 | quick | 1.178 | 0.906 | 1.02 | 4.310 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 3.7x | identical weights |
| 500,000 | optimal | 1.705 | 1.309 | 0.99 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | subclass | 1.563 | 1.534 | 1.02 | 4.180 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.7x | identical weights |
| 1,000,000 | nearest_caliper | 2.106 | 1.894 | 1.01 | 8.730 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 4.1x | identical weights |
| 1,000,000 | nearest_exact | 2.175 | 1.948 | 1.02 | 205.1 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 94.3x | identical weights |
| 1,000,000 | quick | 2.131 | 1.926 | 1.02 | 9.730 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 4.6x | identical weights |
| 1,000,000 | nearest_mahal_exact_blk | 4.880 | 4.392 | 4.31 | 50.8 |  | follow-up run (2026-12-19) | 10.4x | identical weights |
| 1,000,000 | full | 7.949 | 7.432 | 1.00 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | nearest_replace | 1.839 | 1.594 | 1.37 | 3.780 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.1x | identical weights |
| 1,000,000 | cem | 0.483 | 0.491 | 0.97 | 1.330 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.8x | identical weights |
| 1,000,000 | optimal_exact_blk | 3.035 | 2.773 | 1.03 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 1,000,000 | nearest_mahal | 55.5 | 55.0 | 4.35 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | nearest_ratio2 | 2.394 | 2.193 | 1.04 | 675.0 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 281.9x | identical weights |
| 1,000,000 | summary | 5.018 | 4.982 | 0.99 | 6.550 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 1.3x | identical weights |
| 1,000,000 | optimal | 2.937 | 2.692 | 1.01 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | full_caliper | 8.059 | 7.546 | 1.00 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 1,000,000 | full_exact_blk | 3.600 | 3.372 | 1.01 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 1,000,000 | nearest | 2.141 | 1.869 | 1.00 | 42.3 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 19.8x | identical weights |
