# fastmatchit vs R MatchIt: speed and agreement

Machine: AMD Ryzen 5 5600G with Radeon Graphics, 12 logical cores, 17.0 GB RAM; Windows-11-10.0.26300-SP0
Software: fastmatchit 0.1.8, Python 3.12.9, numba 0.68.1; R version 4.6.1 (2026-06-24 ucrt), MatchIt 4.8.2, optmatch 0.10.8
Date: 2026-12-20 20:49. Threads requested: 1.
Protocol: 3 fresh processes per cell and package (R: 1 above n = 100,000); per process one first call and 2 steady-state calls (R above that size: first call only); calls under 0.1 s batched; randomized method order and package order.

Seconds per call (median). 'first' = first call in a fresh process; 'steady' = later calls in the same process. cpu/wall = CPU time over wall time of the first call. Speedups use first calls (R above 100,000 units has first calls only).

| n | method | py first | py steady | py cpu/wall | R first | R steady | R source | speedup (first) | agreement |
|---|---|---|---|---|---|---|---|---|---|
| 1,000 | summary | 0.042 | 0.007 | 0.79 | 0.020 | 0.009 | reused: 2026-12-19 11:33 | 0.5x | identical weights |
| 1,000 | optimal_exact_blk | 0.336 | 0.020 | 0.78 | 6.200 | 5.695 | reused: 2026-12-19 11:33 | 18.5x | total distance py/R = 1.000000 |
| 1,000 | optimal | 0.290 | 0.006 | 0.77 | 0.610 | 0.105 | reused: 2026-12-19 11:33 | 2.1x | total distance py/R = 0.998662 |
| 1,000 | nearest_caliper | 0.281 | 0.006 | 0.93 | 0.110 | 0.007 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | nearest_ratio2 | 0.268 | 0.005 | 0.92 | 0.110 | 0.009 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | nearest | 0.271 | 0.005 | 0.92 | 0.110 | 0.006 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | subclass | 0.059 | 0.005 | 0.89 | 0.110 | 0.007 | reused: 2026-12-19 11:33 | 1.9x | identical weights |
| 1,000 | full_caliper | 0.348 | 0.008 | 0.88 | 0.670 | 0.160 | reused: 2026-12-19 11:33 | 1.9x | total distance py/R = 0.962696 |
| 1,000 | quick | 0.297 | 0.006 | 0.98 | 0.120 | 0.009 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | full_exact_blk | 0.477 | 0.122 | 0.90 | 6.280 | 5.585 | reused: 2026-12-19 11:33 | 13.2x | total distance py/R = 0.999989 |
| 1,000 | nearest_replace | 0.332 | 0.006 | 0.77 | 0.110 | 0.007 | reused: 2026-12-19 11:33 | 0.3x | identical weights |
| 1,000 | nearest_mahal | 0.273 | 0.008 | 0.80 | 0.110 | 0.010 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | nearest_mahal_exact_blk | 0.277 | 0.005 | 0.90 | 0.220 | 0.020 | reused: 2026-12-19 11:33 | 0.8x | identical weights |
| 1,000 | full | 0.404 | 0.008 | 0.87 | 2.020 | 1.505 | reused: 2026-12-19 11:33 | 5.0x | total distance py/R = 0.981952 |
| 1,000 | nearest_exact | 0.308 | 0.006 | 0.91 | 0.120 | 0.009 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 1,000 | cem | 0.008 | 0.005 | 0.00 | 0.130 | 0.007 | reused: 2026-12-19 11:33 | 16.8x | identical weights |
| 10,000 | nearest_mahal_exact_blk | 0.281 | 0.018 | 0.89 | 0.140 | 0.032 | reused: 2026-12-19 11:33 | 0.5x | identical weights |
| 10,000 | full | 0.365 | 0.032 | 0.92 | 141.6 | 142.0 | reused: 2026-12-19 11:33 | 387.7x | total distance py/R = 0.709960 |
| 10,000 | nearest_caliper | 0.306 | 0.018 | 0.91 | 0.140 | 0.034 | reused: 2026-12-19 11:33 | 0.5x | identical weights |
| 10,000 | summary | 0.057 | 0.034 | 1.10 | 0.060 | 0.066 | reused: 2026-12-19 11:33 | 1.1x | identical weights |
| 10,000 | full_caliper | 0.351 | 0.034 | 0.82 | 11.0 | 10.0 | reused: 2026-12-19 11:33 | 31.3x | total distance py/R = 0.606015 |
| 10,000 | full_exact_blk | 0.470 | 0.152 | 0.93 | 18.1 | 17.5 | reused: 2026-12-19 11:33 | 38.6x | total distance py/R = 0.999869 |
| 10,000 | optimal_exact_blk | 0.323 | 0.047 | 0.87 | 15.4 | 14.5 | reused: 2026-12-19 11:33 | 47.7x | total distance py/R = 0.999834 |
| 10,000 | nearest_mahal | 0.574 | 0.284 | 0.87 | 0.600 | 0.490 | reused: 2026-12-19 11:33 | 1.0x | identical weights |
| 10,000 | cem | 0.011 | 0.009 | 1.34 | 0.120 | 0.018 | reused: 2026-12-19 11:33 | 10.6x | identical weights |
| 10,000 | optimal | 0.299 | 0.026 | 0.73 | 6.310 | 5.560 | reused: 2026-12-19 11:33 | 21.1x | total distance py/R = 0.999196 |
| 10,000 | nearest_exact | 0.328 | 0.017 | 0.91 | 0.140 | 0.043 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 10,000 | quick | 0.328 | 0.017 | 0.78 | 0.190 | 0.055 | reused: 2026-12-19 11:33 | 0.6x | identical weights |
| 10,000 | nearest_replace | 0.325 | 0.015 | 0.83 | 0.140 | 0.032 | reused: 2026-12-19 11:33 | 0.4x | identical weights |
| 10,000 | subclass | 0.066 | 0.014 | 0.95 | 0.140 | 0.036 | reused: 2026-12-19 11:33 | 2.1x | identical weights |
| 10,000 | nearest | 0.270 | 0.016 | 0.90 | 0.140 | 0.034 | reused: 2026-12-19 11:33 | 0.5x | identical weights |
| 10,000 | nearest_ratio2 | 0.308 | 0.017 | 0.71 | 0.180 | 0.063 | reused: 2026-12-19 11:33 | 0.6x | identical weights |
| 100,000 | optimal | 0.503 | 0.236 | 0.87 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | optimal_exact_blk | 0.541 | 0.269 | 0.92 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | nearest_replace | 0.416 | 0.140 | 0.90 | 0.500 | 0.430 | reused: 2026-12-19 11:33 | 1.2x | identical weights |
| 100,000 | full_exact_blk | 0.746 | 0.385 | 0.92 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | nearest_mahal_exact_blk | 0.601 | 0.359 | 0.95 | 0.820 | 0.675 | reused: 2026-12-19 11:33 | 1.4x | identical weights |
| 100,000 | subclass | 0.178 | 0.118 | 0.96 | 0.580 | 0.440 | reused: 2026-12-19 11:33 | 3.3x | identical weights |
| 100,000 | quick | 0.425 | 0.153 | 0.85 | 0.910 | 0.715 | reused: 2026-12-19 11:33 | 2.1x | identical weights |
| 100,000 | nearest_caliper | 0.418 | 0.153 | 0.88 | 0.540 | 0.420 | reused: 2026-12-19 11:33 | 1.3x | identical weights |
| 100,000 | nearest_exact | 0.446 | 0.155 | 0.89 | 1.230 | 1.105 | reused: 2026-12-19 11:33 | 2.8x | identical weights |
| 100,000 | cem | 0.049 | 0.049 | 1.26 | 0.270 | 0.120 | reused: 2026-12-19 11:33 | 5.5x | identical weights |
| 100,000 | nearest_mahal | 4.159 | 3.601 | 0.97 | 39.8 | 41.5 | reused: 2026-12-19 11:33 | 9.6x | identical weights |
| 100,000 | nearest_ratio2 | 0.471 | 0.173 | 0.96 | 5.510 | 5.360 | reused: 2026-12-19 11:33 | 11.7x | identical weights |
| 100,000 | full_caliper | 0.725 | 0.389 | 0.94 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | full | 0.696 | 0.417 | 0.94 | out of memory Execution halted |  | reused: 2026-12-19 11:33 |  |  |
| 100,000 | summary | 0.422 | 0.393 | 0.93 | 0.640 | 0.625 | reused: 2026-12-19 11:33 | 1.5x | identical weights |
| 100,000 | nearest | 0.421 | 0.178 | 0.94 | 0.680 | 0.515 | reused: 2026-12-19 11:33 | 1.6x | identical weights |
| 500,000 | nearest_mahal_exact_blk | 4.293 | 3.734 | 0.97 | 12.6 |  | follow-up run (2026-12-19) | 2.9x | identical weights |
| 500,000 | cem | 0.252 | 0.259 | 0.97 | 0.720 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.9x | identical weights |
| 500,000 | nearest_replace | 1.079 | 0.809 | 0.96 | 1.900 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 1.8x | identical weights |
| 500,000 | subclass | 0.745 | 0.752 | 0.95 | 2.150 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.9x | identical weights |
| 500,000 | optimal_exact_blk | 1.786 | 1.362 | 0.95 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 500,000 | nearest_caliper | 1.214 | 0.930 | 0.93 | 3.040 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.5x | identical weights |
| 500,000 | nearest_mahal | 64.8 | 63.8 | 0.99 | timeout |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 500,000 | summary | 2.422 | 2.354 | 1.00 | 3.170 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 1.3x | identical weights |
| 500,000 | full_exact_blk | 2.098 | 1.690 | 0.96 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 500,000 | nearest_exact | 1.284 | 0.940 | 0.96 | 24.2 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 18.8x | identical weights |
| 500,000 | nearest_ratio2 | 1.345 | 1.023 | 0.94 | 236.2 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 175.6x | identical weights |
| 500,000 | full | 3.670 | 3.252 | 0.97 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 500,000 | nearest | 1.216 | 0.925 | 0.98 | 11.8 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 9.7x | identical weights |
| 500,000 | full_caliper | 3.796 | 3.353 | 0.97 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 500,000 | quick | 1.221 | 0.936 | 0.94 | 4.310 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 3.5x | identical weights |
| 500,000 | optimal | 1.730 | 1.313 | 0.97 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | subclass | 1.632 | 1.596 | 0.99 | 4.180 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.6x | identical weights |
| 1,000,000 | nearest_caliper | 2.106 | 1.885 | 0.98 | 8.730 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 4.1x | identical weights |
| 1,000,000 | nearest_exact | 2.194 | 1.975 | 0.97 | 205.1 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 93.5x | identical weights |
| 1,000,000 | quick | 2.143 | 1.950 | 0.97 | 9.730 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 4.5x | identical weights |
| 1,000,000 | nearest_mahal_exact_blk | 11.3 | 10.9 | 0.98 | 50.8 |  | follow-up run (2026-12-19) | 4.5x | identical weights |
| 1,000,000 | full | 7.926 | 7.476 | 0.98 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | nearest_replace | 1.938 | 1.664 | 0.97 | 3.780 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.0x | identical weights |
| 1,000,000 | cem | 0.481 | 0.496 | 0.98 | 1.330 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 2.8x | identical weights |
| 1,000,000 | optimal_exact_blk | 3.034 | 2.786 | 0.98 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 1,000,000 | nearest_mahal | 156.9 | 155.9 | 0.99 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | nearest_ratio2 | 2.400 | 2.212 | 0.97 | 675.0 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 281.3x | identical weights |
| 1,000,000 | summary | 5.045 | 5.000 | 0.99 | 6.550 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 1.3x | identical weights |
| 1,000,000 | optimal | 2.941 | 2.728 | 0.97 | not run (failed at smaller n) |  | reused: run of 2026-12-16 06:06 for n > 100,000 |  |  |
| 1,000,000 | full_caliper | 8.118 | 7.669 | 0.98 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 1,000,000 | full_exact_blk | 3.617 | 3.400 | 0.98 | not run (failed at smaller n) |  | reused: 2026-12-19 11:33 |  |  |
| 1,000,000 | nearest | 2.140 | 1.971 | 0.96 | 42.3 |  | reused: run of 2026-12-16 06:06 for n > 100,000 | 19.8x | identical weights |
