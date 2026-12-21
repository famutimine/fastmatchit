# fastmatchit vs R MatchIt: speed and agreement

Machine: AMD Ryzen 5 5600G with Radeon Graphics, 12 logical cores, 17.0 GB RAM; Windows-11-10.0.26300-SP0
Software: fastmatchit 0.1.9, Python 3.12.9, numba 0.68.1; R version 4.6.1 (2026-06-24 ucrt), MatchIt 4.8.2, optmatch 0.10.8
Date: 2026-12-21 07:14. Threads requested: default (all logical CPUs).
Protocol: 3 fresh processes per cell and package (R: 1 above n = 100,000); per process one first call and 2 steady-state calls (R above that size: first call only); calls under 0.1 s batched; randomized method order and package order.

Seconds per call (median). 'first' = first call in a fresh process; 'steady' = later calls in the same process. cpu/wall = CPU time over wall time of the first call. Speedups use first calls (R above 100,000 units has first calls only).

| n | method | py first | py steady | py cpu/wall | R first | R steady | R source | speedup (first) | agreement |
|---|---|---|---|---|---|---|---|---|---|
| 1,000 | summary | 0.030 | 0.007 | 1.06 | 0.020 | 0.009 | reused: 2026-12-19 11:33 | 0.7x | identical weights |
| 1,000 | optimal_exact_blk | 0.370 | 0.020 | 0.76 | 6.200 | 5.695 | reused: 2026-12-19 11:33 | 16.8x | total distance py/R = 1.000000 |
| 1,000 | optimal | 0.282 | 0.007 | 0.91 | 0.610 | 0.105 | reused: 2026-12-19 11:33 | 2.2x | total distance py/R = 0.998662 |
| 1,000 | nearest_caliper | 0.269 | 0.005 | 0.87 | 0.110 | 0.007 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | nearest_ratio2 | 0.265 | 0.005 | 0.94 | 0.110 | 0.009 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | nearest | 0.258 | 0.005 | 0.93 | 0.110 | 0.006 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | subclass | 0.040 | 0.005 | 1.16 | 0.110 | 0.007 | reused: 2026-12-19 11:33 | 2.7x | identical weights |
| 1,000 | full_caliper | 0.310 | 0.008 | 0.92 | 0.670 | 0.160 | reused: 2026-12-19 11:33 | 2.2x | total distance py/R = 0.962696 |
| 1,000 | quick | 0.251 | 0.005 | 0.93 | 0.120 | 0.009 | reused: 2026-12-19 11:33 | 0.5x | identical weights |
| 1,000 | full_exact_blk | 0.407 | 0.093 | 0.85 | 6.280 | 5.585 | reused: 2026-12-19 11:33 | 15.4x | total distance py/R = 0.999989 |
| 1,000 | nearest_replace | 0.296 | 0.006 | 1.02 | 0.110 | 0.007 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | nearest_mahal | 0.261 | 0.007 | 0.99 | 0.110 | 0.010 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | nearest_mahal_exact_blk | 0.263 | 0.005 | 0.96 | 0.220 | 0.020 | reused: 2026-12-19 11:33 | 0.8x | identical weights |
| 1,000 | full | 0.321 | 0.007 | 0.88 | 2.020 | 1.505 | reused: 2026-12-19 11:33 | 6.3x | total distance py/R = 0.981952 |
| 1,000 | nearest_exact | 0.253 | 0.006 | 0.78 | 0.120 | 0.009 | reused: 2026-12-19 11:33 | 0.5x | identical weights |
| 1,000 | cem | 0.008 | 0.005 | 1.99 | 0.130 | 0.007 | reused: 2026-12-19 11:33 | 17.1x | identical weights |
| 10,000 | nearest_mahal_exact_blk | 0.265 | 0.018 | 0.94 | 0.140 | 0.032 | reused: 2026-12-19 11:33 | 0.5x | identical weights |
| 10,000 | full | 0.413 | 0.031 | 0.83 | 141.6 | 142.0 | reused: 2026-12-19 11:33 | 342.8x | total distance py/R = 0.709960 |
| 10,000 | nearest_caliper | 0.284 | 0.015 | 0.96 | 0.140 | 0.034 | reused: 2026-12-19 11:33 | 0.5x | identical weights |
| 10,000 | summary | 0.057 | 0.034 | 1.05 | 0.060 | 0.066 | reused: 2026-12-19 11:33 | 1.1x | identical weights |
| 10,000 | full_caliper | 0.348 | 0.034 | 0.80 | 11.0 | 10.0 | reused: 2026-12-19 11:33 | 31.5x | total distance py/R = 0.606015 |
| 10,000 | full_exact_blk | 0.464 | 0.141 | 0.95 | 18.1 | 17.5 | reused: 2026-12-19 11:33 | 39.1x | total distance py/R = 0.999869 |
| 10,000 | optimal_exact_blk | 0.321 | 0.048 | 0.92 | 15.4 | 14.5 | reused: 2026-12-19 11:33 | 48.0x | total distance py/R = 0.999834 |
| 10,000 | nearest_mahal | 0.543 | 0.297 | 0.87 | 0.600 | 0.490 | reused: 2026-12-19 11:33 | 1.1x | identical weights |
| 10,000 | cem | 0.011 | 0.009 | 1.34 | 0.120 | 0.018 | reused: 2026-12-19 11:33 | 10.6x | identical weights |
| 10,000 | optimal | 0.304 | 0.026 | 0.77 | 6.310 | 5.560 | reused: 2026-12-19 11:33 | 20.8x | total distance py/R = 0.999196 |
| 10,000 | nearest_exact | 0.340 | 0.017 | 0.85 | 0.140 | 0.043 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 10,000 | quick | 0.291 | 0.017 | 0.76 | 0.190 | 0.055 | reused: 2026-12-19 11:33 | 0.7x | identical weights |
| 10,000 | nearest_replace | 0.384 | 0.017 | 1.05 | 0.140 | 0.032 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 10,000 | subclass | 0.064 | 0.013 | 0.97 | 0.140 | 0.036 | reused: 2026-12-19 11:33 | 2.2x | identical weights |
| 10,000 | nearest | 0.293 | 0.015 | 0.80 | 0.140 | 0.034 | reused: 2026-12-19 11:33 | 0.5x | identical weights |
| 10,000 | nearest_ratio2 | 0.277 | 0.016 | 0.83 | 0.180 | 0.063 | reused: 2026-12-19 11:33 | 0.6x | identical weights |
| 100,000 | optimal | 0.519 | 0.243 | 0.87 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | optimal_exact_blk | 0.533 | 0.265 | 0.94 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | nearest_replace | 0.427 | 0.143 | 1.11 | 0.500 | 0.430 | reused: 2026-12-19 11:33 | 1.2x | identical weights |
| 100,000 | full_exact_blk | 0.710 | 0.388 | 0.95 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | nearest_mahal_exact_blk | 0.947 | 0.768 | 1.39 | 0.820 | 0.675 | reused: 2026-12-19 11:33 | 0.9x | identical weights |
| 100,000 | subclass | 0.156 | 0.113 | 0.81 | 0.580 | 0.440 | reused: 2026-12-19 11:33 | 3.7x | identical weights |
| 100,000 | quick | 0.420 | 0.146 | 0.97 | 0.910 | 0.715 | reused: 2026-12-19 11:33 | 2.2x | identical weights |
| 100,000 | nearest_caliper | 0.433 | 0.148 | 0.91 | 0.540 | 0.420 | reused: 2026-12-19 11:33 | 1.2x | identical weights |
| 100,000 | nearest_exact | 0.399 | 0.152 | 0.92 | 1.230 | 1.105 | reused: 2026-12-19 11:33 | 3.1x | identical weights |
| 100,000 | cem | 0.048 | 0.047 | 0.97 | 0.270 | 0.120 | reused: 2026-12-19 11:33 | 5.6x | identical weights |
| 100,000 | nearest_mahal | 1.270 | 0.992 | 3.89 | 39.8 | 41.5 | reused: 2026-12-19 11:33 | 31.3x | identical weights |
| 100,000 | nearest_ratio2 | 0.419 | 0.149 | 0.90 | 5.510 | 5.360 | reused: 2026-12-19 11:33 | 13.2x | identical weights |
| 100,000 | full_caliper | 0.698 | 0.380 | 0.92 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | full | 0.703 | 0.381 | 0.95 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | summary | 0.400 | 0.385 | 1.00 | 0.640 | 0.625 | reused: 2026-12-19 11:33 | 1.6x | identical weights |
| 100,000 | nearest | 0.442 | 0.147 | 0.85 | 0.680 | 0.515 | reused: 2026-12-19 11:33 | 1.5x | identical weights |
| 500,000 | nearest_mahal_exact_blk | 2.692 | 2.340 | 2.41 | 12.6 |  | follow-up run (2026-12-19) | 4.7x | identical weights |
| 500,000 | cem | 0.244 | 0.250 | 1.03 | 0.720 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 3.0x | identical weights |
| 500,000 | nearest_replace | 1.046 | 0.761 | 1.34 | 1.900 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 1.8x | identical weights |
| 500,000 | subclass | 0.729 | 0.727 | 1.10 | 2.150 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.9x | identical weights |
| 500,000 | optimal_exact_blk | 1.741 | 1.351 | 0.99 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 500,000 | nearest_caliper | 1.233 | 0.916 | 1.06 | 3.040 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.5x | identical weights |
| 500,000 | nearest_mahal | 18.2 | 17.2 | 5.59 | timeout |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 500,000 | summary | 2.445 | 2.417 | 0.98 | 3.170 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 1.3x | identical weights |
| 500,000 | full_exact_blk | 2.050 | 1.613 | 0.99 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 500,000 | nearest_exact | 1.252 | 0.939 | 1.02 | 24.2 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 19.3x | identical weights |
| 500,000 | nearest_ratio2 | 1.334 | 1.020 | 0.98 | 236.2 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 177.1x | identical weights |
| 500,000 | full | 3.740 | 3.281 | 0.98 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 500,000 | nearest | 1.235 | 0.903 | 1.01 | 11.8 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 9.5x | identical weights |
| 500,000 | full_caliper | 4.067 | 3.498 | 0.98 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 500,000 | quick | 1.174 | 0.902 | 1.00 | 4.310 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 3.7x | identical weights |
| 500,000 | optimal | 1.708 | 1.315 | 0.98 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | subclass | 1.456 | 1.398 | 1.07 | 4.180 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.9x | identical weights |
| 1,000,000 | nearest_caliper | 2.103 | 1.868 | 1.04 | 8.730 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 4.2x | identical weights |
| 1,000,000 | nearest_exact | 2.203 | 1.939 | 1.02 | 205.1 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 93.1x | identical weights |
| 1,000,000 | quick | 2.130 | 1.908 | 1.03 | 9.730 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 4.6x | identical weights |
| 1,000,000 | nearest_mahal_exact_blk | 4.862 | 4.452 | 3.77 | 50.8 |  | follow-up run (2026-12-19) | 10.5x | identical weights |
| 1,000,000 | full | 8.519 | 8.093 | 0.98 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | nearest_replace | 1.859 | 1.551 | 1.47 | 3.780 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.0x | identical weights |
| 1,000,000 | cem | 0.490 | 0.497 | 0.96 | 1.330 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.7x | identical weights |
| 1,000,000 | optimal_exact_blk | 3.187 | 2.894 | 0.98 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 1,000,000 | nearest_mahal | 56.2 | 56.3 | 4.36 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | nearest_ratio2 | 2.378 | 2.161 | 1.05 | 675.0 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 283.9x | identical weights |
| 1,000,000 | summary | 5.139 | 4.976 | 0.98 | 6.550 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 1.3x | identical weights |
| 1,000,000 | optimal | 3.107 | 2.685 | 1.02 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | full_caliper | 8.182 | 7.594 | 0.98 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 1,000,000 | full_exact_blk | 3.575 | 3.310 | 0.99 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 1,000,000 | nearest | 2.086 | 1.872 | 1.06 | 42.3 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 20.3x | identical weights |
