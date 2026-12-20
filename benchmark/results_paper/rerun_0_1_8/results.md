# fastmatchit vs R MatchIt: speed and agreement

Machine: AMD Ryzen 5 5600G with Radeon Graphics, 12 logical cores, 17.0 GB RAM; Windows-11-10.0.26300-SP0
Software: fastmatchit 0.1.8, Python 3.12.9, numba 0.68.1; R not run, MatchIt , optmatch 
Date: 2026-12-20 13:37. Threads requested: 1.
Protocol: 3 fresh processes per cell and package (R: 1 above n = 100,000); per process one first call and 2 steady-state calls (R above that size: first call only); calls under 0.1 s batched; randomized method order and package order.

Seconds per call (median). 'first' = first call in a fresh process; 'steady' = later calls in the same process. cpu/wall = CPU time over wall time of the first call. Speedups use first calls (R above 100,000 units has first calls only).

| n | method | py first | py steady | py cpu/wall | R first | R steady | R source | speedup (first) | agreement |
|---|---|---|---|---|---|---|---|---|---|
| 1,000 | full_exact_blk | 0.463 | 0.103 | 0.90 | skipped |  |  |  |  |
| 1,000 | full | 0.378 | 0.008 | 0.99 | skipped |  |  |  |  |
| 1,000 | full_caliper | 0.413 | 0.009 | 0.86 | skipped |  |  |  |  |
| 1,000 | optimal | 0.285 | 0.007 | 0.86 | skipped |  |  |  |  |
| 1,000 | optimal_exact_blk | 0.311 | 0.019 | 0.75 | skipped |  |  |  |  |
| 10,000 | full_caliper | 0.373 | 0.038 | 0.84 | skipped |  |  |  |  |
| 10,000 | optimal | 0.323 | 0.027 | 0.87 | skipped |  |  |  |  |
| 10,000 | full | 0.405 | 0.032 | 0.83 | skipped |  |  |  |  |
| 10,000 | full_exact_blk | 0.477 | 0.148 | 0.88 | skipped |  |  |  |  |
| 10,000 | optimal_exact_blk | 0.342 | 0.048 | 0.78 | skipped |  |  |  |  |
| 100,000 | full_caliper | 0.711 | 0.388 | 0.92 | skipped |  |  |  |  |
| 100,000 | optimal | 0.501 | 0.246 | 0.92 | skipped |  |  |  |  |
| 100,000 | full_exact_blk | 0.713 | 0.391 | 0.94 | skipped |  |  |  |  |
| 100,000 | optimal_exact_blk | 0.542 | 0.298 | 0.89 | skipped |  |  |  |  |
| 100,000 | full | 0.715 | 0.401 | 0.94 | skipped |  |  |  |  |
| 500,000 | optimal | 1.689 | 1.315 | 0.95 | skipped |  |  |  |  |
| 500,000 | full | 3.666 | 3.234 | 0.98 | skipped |  |  |  |  |
| 500,000 | optimal_exact_blk | 1.768 | 1.356 | 0.96 | skipped |  |  |  |  |
| 500,000 | full_caliper | 3.840 | 3.290 | 0.98 | skipped |  |  |  |  |
| 500,000 | full_exact_blk | 2.080 | 1.621 | 0.95 | skipped |  |  |  |  |
| 1,000,000 | optimal | 2.944 | 2.717 | 0.98 | skipped |  |  |  |  |
| 1,000,000 | optimal_exact_blk | 3.066 | 2.849 | 0.97 | skipped |  |  |  |  |
| 1,000,000 | full | 7.974 | 7.528 | 0.98 | skipped |  |  |  |  |
| 1,000,000 | full_caliper | 8.177 | 7.627 | 0.98 | skipped |  |  |  |  |
| 1,000,000 | full_exact_blk | 3.620 | 3.390 | 0.98 | skipped |  |  |  |  |
