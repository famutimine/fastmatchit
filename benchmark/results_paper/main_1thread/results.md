# fastmatchit vs R MatchIt: speed and agreement

Machine: AMD Ryzen 5 5600G with Radeon Graphics, 12 logical cores, 17.0 GB RAM; Windows-11-10.0.26300-SP0
Software: fastmatchit 0.1.9, Python 3.12.9, numba 0.68.1; R version 4.6.1 (2026-06-24 ucrt), MatchIt 4.8.2, optmatch 0.10.8
Date: 2026-12-21 06:14. Threads requested: 1.
Protocol: 3 fresh processes per cell and package (R: 1 above n = 100,000); per process one first call and 2 steady-state calls (R above that size: first call only); calls under 0.1 s batched; randomized method order and package order.

Seconds per call (median). 'first' = first call in a fresh process; 'steady' = later calls in the same process. cpu/wall = CPU time over wall time of the first call. Speedups use first calls (R above 100,000 units has first calls only).

| n | method | py first | py steady | py cpu/wall | R first | R steady | R source | speedup (first) | agreement |
|---|---|---|---|---|---|---|---|---|---|
| 1,000 | summary | 0.038 | 0.008 | 1.04 | 0.020 | 0.009 | reused: 2026-12-19 11:33 | 0.5x | identical weights |
| 1,000 | optimal_exact_blk | 0.326 | 0.022 | 0.82 | 6.200 | 5.695 | reused: 2026-12-19 11:33 | 19.0x | total distance py/R = 1.000000 |
| 1,000 | optimal | 0.333 | 0.007 | 0.84 | 0.610 | 0.105 | reused: 2026-12-19 11:33 | 1.8x | total distance py/R = 0.998662 |
| 1,000 | nearest_caliper | 0.312 | 0.006 | 0.85 | 0.110 | 0.007 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | nearest_ratio2 | 0.306 | 0.006 | 0.80 | 0.110 | 0.009 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | nearest | 0.313 | 0.006 | 0.81 | 0.110 | 0.006 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | subclass | 0.062 | 0.006 | 0.80 | 0.110 | 0.007 | reused: 2026-12-19 11:33 | 1.8x | identical weights |
| 1,000 | full_caliper | 0.367 | 0.009 | 0.94 | 0.670 | 0.160 | reused: 2026-12-19 11:33 | 1.8x | total distance py/R = 0.962696 |
| 1,000 | quick | 0.315 | 0.006 | 0.84 | 0.120 | 0.009 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | full_exact_blk | 0.474 | 0.105 | 0.91 | 6.280 | 5.585 | reused: 2026-12-19 11:33 | 13.3x | total distance py/R = 0.999989 |
| 1,000 | nearest_replace | 0.318 | 0.006 | 0.93 | 0.110 | 0.007 | reused: 2026-12-19 11:33 | 0.3x | identical weights |
| 1,000 | nearest_mahal | 0.363 | 0.008 | 0.73 | 0.110 | 0.010 | reused: 2026-12-19 11:33 | 0.3x | identical weights |
| 1,000 | nearest_mahal_exact_blk | 0.298 | 0.006 | 0.77 | 0.220 | 0.020 | reused: 2026-12-19 11:33 | 0.7x | identical weights |
| 1,000 | full | 0.388 | 0.008 | 0.89 | 2.020 | 1.505 | reused: 2026-12-19 11:33 | 5.2x | total distance py/R = 0.981952 |
| 1,000 | nearest_exact | 0.312 | 0.007 | 0.78 | 0.120 | 0.009 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | cem | 0.009 | 0.006 | 0.00 | 0.130 | 0.007 | reused: 2026-12-19 11:33 | 14.4x | identical weights |
| 10,000 | nearest_mahal_exact_blk | 0.321 | 0.019 | 0.97 | 0.140 | 0.032 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 10,000 | full | 0.423 | 0.035 | 0.91 | 141.6 | 142.0 | reused: 2026-12-19 11:33 | 335.2x | total distance py/R = 0.709960 |
| 10,000 | nearest_caliper | 0.313 | 0.016 | 0.86 | 0.140 | 0.034 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 10,000 | summary | 0.063 | 0.037 | 1.07 | 0.060 | 0.066 | reused: 2026-12-19 11:33 | 1.0x | identical weights |
| 10,000 | full_caliper | 0.404 | 0.037 | 0.89 | 11.0 | 10.0 | reused: 2026-12-19 11:33 | 27.1x | total distance py/R = 0.606015 |
| 10,000 | full_exact_blk | 0.562 | 0.187 | 0.93 | 18.1 | 17.5 | reused: 2026-12-19 11:33 | 32.3x | total distance py/R = 0.999869 |
| 10,000 | optimal_exact_blk | 0.364 | 0.053 | 0.80 | 15.4 | 14.5 | reused: 2026-12-19 11:33 | 42.4x | total distance py/R = 0.999834 |
| 10,000 | nearest_mahal | 0.608 | 0.304 | 0.95 | 0.600 | 0.490 | reused: 2026-12-19 11:33 | 1.0x | identical weights |
| 10,000 | cem | 0.012 | 0.010 | 1.29 | 0.120 | 0.018 | reused: 2026-12-19 11:33 | 9.9x | identical weights |
| 10,000 | optimal | 0.361 | 0.029 | 0.83 | 6.310 | 5.560 | reused: 2026-12-19 11:33 | 17.5x | total distance py/R = 0.999196 |
| 10,000 | nearest_exact | 0.330 | 0.018 | 0.81 | 0.140 | 0.043 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 10,000 | quick | 0.321 | 0.017 | 0.93 | 0.190 | 0.055 | reused: 2026-12-19 11:33 | 0.6x | identical weights |
| 10,000 | nearest_replace | 0.333 | 0.016 | 0.87 | 0.140 | 0.032 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 10,000 | subclass | 0.076 | 0.014 | 0.99 | 0.140 | 0.036 | reused: 2026-12-19 11:33 | 1.8x | identical weights |
| 10,000 | nearest | 0.321 | 0.018 | 0.89 | 0.140 | 0.034 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 10,000 | nearest_ratio2 | 0.324 | 0.018 | 0.85 | 0.180 | 0.063 | reused: 2026-12-19 11:33 | 0.6x | identical weights |
| 100,000 | optimal | 0.577 | 0.269 | 0.92 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | optimal_exact_blk | 0.607 | 0.297 | 0.90 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | nearest_replace | 0.453 | 0.152 | 0.93 | 0.500 | 0.430 | reused: 2026-12-19 11:33 | 1.1x | identical weights |
| 100,000 | full_exact_blk | 0.825 | 0.447 | 0.99 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | nearest_mahal_exact_blk | 0.597 | 0.353 | 0.94 | 0.820 | 0.675 | reused: 2026-12-19 11:33 | 1.4x | identical weights |
| 100,000 | subclass | 0.161 | 0.119 | 0.84 | 0.580 | 0.440 | reused: 2026-12-19 11:33 | 3.6x | identical weights |
| 100,000 | quick | 0.405 | 0.143 | 0.92 | 0.910 | 0.715 | reused: 2026-12-19 11:33 | 2.2x | identical weights |
| 100,000 | nearest_caliper | 0.395 | 0.143 | 0.91 | 0.540 | 0.420 | reused: 2026-12-19 11:33 | 1.4x | identical weights |
| 100,000 | nearest_exact | 0.461 | 0.151 | 0.86 | 1.230 | 1.105 | reused: 2026-12-19 11:33 | 2.7x | identical weights |
| 100,000 | cem | 0.047 | 0.047 | 1.00 | 0.270 | 0.120 | reused: 2026-12-19 11:33 | 5.8x | identical weights |
| 100,000 | nearest_mahal | 4.037 | 3.511 | 0.97 | 39.8 | 41.5 | reused: 2026-12-19 11:33 | 9.9x | identical weights |
| 100,000 | nearest_ratio2 | 0.402 | 0.145 | 0.89 | 5.510 | 5.360 | reused: 2026-12-19 11:33 | 13.7x | identical weights |
| 100,000 | full_caliper | 0.673 | 0.372 | 0.93 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | full | 0.720 | 0.364 | 0.96 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | summary | 0.409 | 0.384 | 0.99 | 0.640 | 0.625 | reused: 2026-12-19 11:33 | 1.6x | identical weights |
| 100,000 | nearest | 0.391 | 0.134 | 0.90 | 0.680 | 0.515 | reused: 2026-12-19 11:33 | 1.7x | identical weights |
| 500,000 | nearest_mahal_exact_blk | 4.069 | 3.690 | 0.97 | 12.6 |  | follow-up run (2026-12-19) | 3.1x | identical weights |
| 500,000 | cem | 0.247 | 0.254 | 0.97 | 0.720 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.9x | identical weights |
| 500,000 | nearest_replace | 1.073 | 0.788 | 0.98 | 1.900 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 1.8x | identical weights |
| 500,000 | subclass | 0.746 | 0.740 | 0.93 | 2.150 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.9x | identical weights |
| 500,000 | optimal_exact_blk | 1.735 | 1.357 | 0.94 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 500,000 | nearest_caliper | 1.175 | 0.904 | 0.97 | 3.040 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.6x | identical weights |
| 500,000 | nearest_mahal | 63.7 | 62.8 | 0.98 | timeout |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 500,000 | summary | 2.457 | 2.373 | 0.98 | 3.170 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 1.3x | identical weights |
| 500,000 | full_exact_blk | 2.097 | 1.673 | 0.97 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 500,000 | nearest_exact | 1.241 | 0.951 | 0.95 | 24.2 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 19.5x | identical weights |
| 500,000 | nearest_ratio2 | 1.389 | 1.034 | 0.93 | 236.2 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 170.0x | identical weights |
| 500,000 | full | 3.667 | 3.208 | 0.97 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 500,000 | nearest | 1.205 | 0.899 | 0.92 | 11.8 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 9.8x | identical weights |
| 500,000 | full_caliper | 3.946 | 3.289 | 0.97 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 500,000 | quick | 1.191 | 0.924 | 0.96 | 4.310 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 3.6x | identical weights |
| 500,000 | optimal | 1.767 | 1.382 | 0.97 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | subclass | 1.456 | 1.406 | 0.97 | 4.180 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.9x | identical weights |
| 1,000,000 | nearest_caliper | 2.100 | 1.866 | 0.97 | 8.730 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 4.2x | identical weights |
| 1,000,000 | nearest_exact | 2.210 | 1.959 | 0.96 | 205.1 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 92.8x | identical weights |
| 1,000,000 | quick | 2.127 | 1.906 | 0.96 | 9.730 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 4.6x | identical weights |
| 1,000,000 | nearest_mahal_exact_blk | 11.3 | 10.9 | 0.99 | 50.8 |  | follow-up run (2026-12-19) | 4.5x | identical weights |
| 1,000,000 | full | 7.970 | 7.489 | 0.97 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | nearest_replace | 1.930 | 1.658 | 0.98 | 3.780 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.0x | identical weights |
| 1,000,000 | cem | 0.483 | 0.488 | 1.00 | 1.330 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.8x | identical weights |
| 1,000,000 | optimal_exact_blk | 3.040 | 2.784 | 0.98 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 1,000,000 | nearest_mahal | 154.7 | 154.1 | 0.99 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | nearest_ratio2 | 2.408 | 2.169 | 0.96 | 675.0 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 280.3x | identical weights |
| 1,000,000 | summary | 5.077 | 5.038 | 0.99 | 6.550 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 1.3x | identical weights |
| 1,000,000 | optimal | 2.974 | 2.678 | 0.98 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | full_caliper | 8.108 | 7.619 | 0.98 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 1,000,000 | full_exact_blk | 3.596 | 3.333 | 0.98 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 1,000,000 | nearest | 2.130 | 1.888 | 0.97 | 42.3 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 19.8x | identical weights |
