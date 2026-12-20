# fastmatchit vs R MatchIt: speed and agreement

Machine: AMD Ryzen 5 5600G with Radeon Graphics, 12 logical cores, 17.0 GB RAM; Windows-11-10.0.26300-SP0
Software: fastmatchit 0.1.6, Python 3.12.9, numba 0.68.1; R version 4.6.1 (2026-06-24 ucrt), MatchIt 4.8.2, optmatch 0.10.8
Date: 2026-12-19 11:33. Threads requested: 1.
Protocol: 3 fresh processes per cell and package (R: 1 above n = 100,000); per process one first call and 2 steady-state calls (R above that size: first call only); calls under 0.1 s batched; randomized method order and package order.

Seconds per call (median). 'first' = first call in a fresh process; 'steady' = later calls in the same process. cpu/wall = CPU time over wall time of the first call. Speedups use first calls (R above 100,000 units has first calls only).

| n | method | py first | py steady | py cpu/wall | R first | R steady | R source | speedup (first) | agreement |
|---|---|---|---|---|---|---|---|---|---|
| 1,000 | summary | 0.031 | 0.007 | 1.02 | 0.020 | 0.009 | this run | 0.7x | identical weights |
| 1,000 | optimal_exact_blk | 0.294 | 0.019 | 0.80 | 6.200 | 5.695 | this run | 21.1x | identical weights |
| 1,000 | optimal | 0.281 | 0.006 | 0.66 | 0.610 | 0.105 | this run | 2.2x | total distance py/R = 0.998662 |
| 1,000 | nearest_caliper | 0.270 | 0.005 | 0.85 | 0.110 | 0.007 | this run | 0.4x | identical weights |
| 1,000 | nearest_ratio2 | 0.276 | 0.005 | 0.85 | 0.110 | 0.009 | this run | 0.4x | identical weights |
| 1,000 | nearest | 0.275 | 0.005 | 0.93 | 0.110 | 0.006 | this run | 0.4x | identical weights |
| 1,000 | subclass | 0.056 | 0.005 | 1.06 | 0.110 | 0.007 | this run | 2.0x | identical weights |
| 1,000 | full_caliper | 0.334 | 0.008 | 0.93 | 0.670 | 0.160 | this run | 2.0x | total distance py/R = 0.962696 |
| 1,000 | quick | 0.290 | 0.006 | 0.78 | 0.120 | 0.009 | this run | 0.4x | identical weights |
| 1,000 | full_exact_blk | 0.417 | 0.088 | 0.94 | 6.280 | 5.585 | this run | 15.0x | total distance py/R = 0.999989 |
| 1,000 | nearest_replace | 0.291 | 0.005 | 0.91 | 0.110 | 0.007 | this run | 0.4x | identical weights |
| 1,000 | nearest_mahal | 0.264 | 0.007 | 0.90 | 0.110 | 0.010 | this run | 0.4x | identical weights |
| 1,000 | nearest_mahal_exact_blk | 0.273 | 0.005 | 0.82 | 0.220 | 0.020 | this run | 0.8x | identical weights |
| 1,000 | full | 0.340 | 0.008 | 0.92 | 2.020 | 1.505 | this run | 5.9x | total distance py/R = 0.981952 |
| 1,000 | nearest_exact | 0.267 | 0.006 | 0.94 | 0.120 | 0.009 | this run | 0.4x | identical weights |
| 1,000 | cem | 0.008 | 0.005 | 0.00 | 0.130 | 0.007 | this run | 15.8x | identical weights |
| 10,000 | nearest_mahal_exact_blk | 0.273 | 0.017 | 0.86 | 0.140 | 0.032 | this run | 0.5x | identical weights |
| 10,000 | full | 0.655 | 0.032 | 0.55 | 141.6 | 142.0 | this run | 216.4x | total distance py/R = 0.709960 |
| 10,000 | nearest_caliper | 0.280 | 0.015 | 0.92 | 0.140 | 0.034 | this run | 0.5x | identical weights |
| 10,000 | summary | 0.060 | 0.035 | 1.11 | 0.060 | 0.066 | this run | 1.0x | identical weights |
| 10,000 | full_caliper | 0.349 | 0.033 | 0.81 | 11.0 | 10.0 | this run | 31.4x | total distance py/R = 0.606015 |
| 10,000 | full_exact_blk | 0.452 | 0.129 | 0.90 | 18.1 | 17.5 | this run | 40.2x | total distance py/R = 0.999869 |
| 10,000 | optimal_exact_blk | 0.317 | 0.043 | 0.86 | 15.4 | 14.5 | this run | 48.5x | total distance py/R = 0.999834 |
| 10,000 | nearest_mahal | 0.543 | 0.283 | 0.95 | 0.600 | 0.490 | this run | 1.1x | identical weights |
| 10,000 | cem | 0.013 | 0.008 | 0.92 | 0.120 | 0.018 | this run | 9.1x | identical weights |
| 10,000 | optimal | 0.293 | 0.025 | 0.81 | 6.310 | 5.560 | this run | 21.6x | total distance py/R = 0.999196 |
| 10,000 | nearest_exact | 0.276 | 0.016 | 0.92 | 0.140 | 0.043 | this run | 0.5x | identical weights |
| 10,000 | quick | 0.288 | 0.016 | 0.81 | 0.190 | 0.055 | this run | 0.7x | identical weights |
| 10,000 | nearest_replace | 0.292 | 0.014 | 0.88 | 0.140 | 0.032 | this run | 0.5x | identical weights |
| 10,000 | subclass | 0.067 | 0.013 | 0.47 | 0.140 | 0.036 | this run | 2.1x | identical weights |
| 10,000 | nearest | 0.273 | 0.016 | 0.86 | 0.140 | 0.034 | this run | 0.5x | identical weights |
| 10,000 | nearest_ratio2 | 0.272 | 0.015 | 0.81 | 0.180 | 0.063 | this run | 0.7x | identical weights |
| 100,000 | optimal | 0.521 | 0.238 | 0.87 | out of memory Execution halted |  |  |  |  |
| 100,000 | optimal_exact_blk | 0.520 | 0.272 | 0.90 | out of memory Execution halted |  |  |  |  |
| 100,000 | nearest_replace | 0.417 | 0.129 | 0.93 | 0.500 | 0.430 | this run | 1.2x | identical weights |
| 100,000 | full_exact_blk | 0.691 | 0.398 | 0.95 | out of memory Execution halted |  |  |  |  |
| 100,000 | nearest_mahal_exact_blk | 0.596 | 0.354 | 0.91 | 0.820 | 0.675 | this run | 1.4x | identical weights |
| 100,000 | subclass | 0.156 | 0.112 | 0.90 | 0.580 | 0.440 | this run | 3.7x | identical weights |
| 100,000 | quick | 0.411 | 0.144 | 0.94 | 0.910 | 0.715 | this run | 2.2x | identical weights |
| 100,000 | nearest_caliper | 0.401 | 0.133 | 0.88 | 0.540 | 0.420 | this run | 1.3x | identical weights |
| 100,000 | nearest_exact | 0.406 | 0.138 | 0.95 | 1.230 | 1.105 | this run | 3.0x | identical weights |
| 100,000 | cem | 0.047 | 0.047 | 0.99 | 0.270 | 0.120 | this run | 5.7x | identical weights |
| 100,000 | nearest_mahal | 3.983 | 3.519 | 0.96 | 39.8 | 41.5 | this run | 10.0x | identical weights |
| 100,000 | nearest_ratio2 | 0.395 | 0.143 | 0.87 | 5.510 | 5.360 | this run | 13.9x | identical weights |
| 100,000 | full_caliper | 0.733 | 0.387 | 0.92 | out of memory Execution halted |  |  |  |  |
| 100,000 | full | 0.725 | 0.391 | 0.93 | out of memory Execution halted |  |  |  |  |
| 100,000 | summary | 0.405 | 0.381 | 0.98 | 0.640 | 0.625 | this run | 1.6x | identical weights |
| 100,000 | nearest | 0.420 | 0.137 | 0.91 | 0.680 | 0.515 | this run | 1.6x | identical weights |
| 500,000 | nearest_mahal_exact_blk | 4.139 | 3.876 | 0.96 | 12.6 |  | follow-up run (2026-12-19) | 3.0x | identical weights |
| 500,000 | cem | 0.271 | 0.261 | 0.97 | 0.720 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.7x | identical weights |
| 500,000 | nearest_replace | 1.073 | 0.802 | 0.95 | 1.900 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 1.8x | identical weights |
| 500,000 | subclass | 0.722 | 0.718 | 0.95 | 2.150 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 3.0x | identical weights |
| 500,000 | optimal_exact_blk | 1.774 | 1.341 | 0.96 | not run (failed at smaller n) |  |  |  |  |
| 500,000 | nearest_caliper | 1.260 | 0.899 | 0.96 | 3.040 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.4x | identical weights |
| 500,000 | nearest_mahal | 62.7 | 62.7 | 0.98 | timeout |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 500,000 | summary | 2.446 | 2.344 | 0.98 | 3.170 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 1.3x | identical weights |
| 500,000 | full_exact_blk | 1.993 | 1.601 | 0.96 | not run (failed at smaller n) |  |  |  |  |
| 500,000 | nearest_exact | 1.217 | 0.964 | 0.94 | 24.2 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 19.9x | identical weights |
| 500,000 | nearest_ratio2 | 1.301 | 1.031 | 0.97 | 236.2 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 181.6x | identical weights |
| 500,000 | full | 3.611 | 3.182 | 0.97 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 500,000 | nearest | 1.161 | 0.916 | 0.93 | 11.8 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 10.1x | identical weights |
| 500,000 | full_caliper | 3.761 | 3.294 | 0.97 | not run (failed at smaller n) |  |  |  |  |
| 500,000 | quick | 1.146 | 0.892 | 0.97 | 4.310 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 3.8x | identical weights |
| 500,000 | optimal | 1.650 | 1.364 | 0.98 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | subclass | 1.502 | 1.506 | 0.95 | 4.180 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.8x | identical weights |
| 1,000,000 | nearest_caliper | 2.140 | 1.910 | 0.96 | 8.730 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 4.1x | identical weights |
| 1,000,000 | nearest_exact | 2.214 | 1.980 | 0.98 | 205.1 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 92.6x | identical weights |
| 1,000,000 | quick | 2.197 | 1.969 | 0.98 | 9.730 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 4.4x | identical weights |
| 1,000,000 | nearest_mahal_exact_blk | 11.4 | 11.5 | 0.99 | 50.8 |  | follow-up run (2026-12-19) | 4.5x | identical weights |
| 1,000,000 | full | 8.518 | 8.215 | 0.97 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | nearest_replace | 2.137 | 1.867 | 0.97 | 3.780 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 1.8x | identical weights |
| 1,000,000 | cem | 0.533 | 0.538 | 1.00 | 1.330 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.5x | identical weights |
| 1,000,000 | optimal_exact_blk | 3.088 | 2.812 | 0.97 | not run (failed at smaller n) |  |  |  |  |
| 1,000,000 | nearest_mahal | 156.6 | 154.7 | 0.99 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | nearest_ratio2 | 2.383 | 2.181 | 0.99 | 675.0 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 283.2x | identical weights |
| 1,000,000 | summary | 5.090 | 5.097 | 0.99 | 6.550 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 1.3x | identical weights |
| 1,000,000 | optimal | 3.033 | 2.698 | 0.97 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | full_caliper | 8.466 | 8.001 | 0.96 | not run (failed at smaller n) |  |  |  |  |
| 1,000,000 | full_exact_blk | 3.911 | 3.707 | 0.97 | not run (failed at smaller n) |  |  |  |  |
| 1,000,000 | nearest | 2.395 | 2.151 | 0.95 | 42.3 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 17.7x | identical weights |
