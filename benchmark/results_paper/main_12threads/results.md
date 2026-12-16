# fastmatchit vs R MatchIt: speed and agreement

Machine: AMD Ryzen 5 5600G with Radeon Graphics, 12 logical cores, 17.0 GB RAM; Windows-11-10.0.26300-SP0
Software: fastmatchit 0.1.5, Python 3.12.9, numba 0.68.1; R version 4.6.1 (2026-06-24 ucrt), MatchIt 4.8.2, optmatch 0.10.8
Date: 2026-12-16 06:32; R MatchIt results reused from the run of 2026-12-16 06:06 for n > 0

Threads: default (all). Python runs per cell: 3 (median); R runs per cell: 1 up to n = 100,000, 1 above (median).

Times are seconds for one `matchit()` call, including propensity score estimation (the `summary` row times `summary()` alone). Python times are the median of repeated runs after a warm-up that compiles the Numba kernels. Data loading is excluded.

| n | method | fastmatchit (s) | R MatchIt (s) | speedup | agreement |
|---|---|---|---|---|---|
| 1,000 | nearest | 0.005 | 0.110 | 22x | identical weights |
| 1,000 | nearest_caliper | 0.005 | 0.110 | 23x | identical weights |
| 1,000 | nearest_ratio2 | 0.005 | 0.100 | 19x | identical weights |
| 1,000 | nearest_replace | 0.007 | 0.090 | 13x | identical weights |
| 1,000 | nearest_exact | 0.005 | 0.100 | 19x | identical weights |
| 1,000 | nearest_mahal | 0.007 | 0.120 | 18x | identical weights |
| 1,000 | optimal | 0.006 | 0.650 | 101x | total distance py/R = 0.998662 |
| 1,000 | full | 0.008 | 1.940 | 239x | total distance py/R = 0.981952 |
| 1,000 | quick | 0.005 | 0.120 | 25x | identical weights |
| 1,000 | subclass | 0.005 | 0.130 | 28x | identical weights |
| 1,000 | cem | 0.005 | 0.110 | 22x | identical weights |
| 1,000 | summary | 0.006 | 0.010 | 2x | identical weights |
| 10,000 | nearest | 0.014 | 0.150 | 11x | identical weights |
| 10,000 | nearest_caliper | 0.014 | 0.130 | 9x | identical weights |
| 10,000 | nearest_ratio2 | 0.015 | 0.190 | 13x | identical weights |
| 10,000 | nearest_replace | 0.017 | 0.140 | 8x | identical weights |
| 10,000 | nearest_exact | 0.015 | 0.160 | 10x | identical weights |
| 10,000 | nearest_mahal | 0.271 | 0.600 | 2x | identical weights |
| 10,000 | optimal | 0.024 | 6.470 | 273x | total distance py/R = 0.999196 |
| 10,000 | full | 0.027 | 148.0 | 5386x | total distance py/R = 0.709960 |
| 10,000 | quick | 0.015 | 0.180 | 12x | identical weights |
| 10,000 | subclass | 0.014 | 0.160 | 12x | identical weights |
| 10,000 | cem | 0.008 | 0.110 | 14x | identical weights |
| 10,000 | summary | 0.035 | 0.080 | 2x | identical weights |
| 100,000 | nearest | 0.134 | 0.660 | 5x | identical weights |
| 100,000 | nearest_caliper | 0.137 | 0.570 | 4x | identical weights |
| 100,000 | nearest_ratio2 | 0.138 | 5.670 | 41x | identical weights |
| 100,000 | nearest_replace | 0.137 | 0.500 | 4x | identical weights |
| 100,000 | nearest_exact | 0.146 | 1.250 | 9x | identical weights |
| 100,000 | nearest_mahal | 0.808 | 42.9 | 53x | identical weights |
| 100,000 | optimal | 0.225 | out of memory Execution halted |  |  |
| 100,000 | full | 0.365 | out of memory Execution halted |  |  |
| 100,000 | quick | 0.142 | 0.910 | 6x | identical weights |
| 100,000 | subclass | 0.121 | 0.570 | 5x | identical weights |
| 100,000 | cem | 0.045 | 0.220 | 5x | identical weights |
| 100,000 | summary | 0.400 | 0.680 | 2x | identical weights |
| 500,000 | nearest | 0.927 | 11.8 | 13x |  |
| 500,000 | nearest_caliper | 0.898 | 3.040 | 3x |  |
| 500,000 | nearest_ratio2 | 1.052 | 236.2 | 224x |  |
| 500,000 | nearest_replace | 0.761 | 1.900 | 2x |  |
| 500,000 | nearest_exact | 0.952 | 24.2 | 25x |  |
| 500,000 | nearest_mahal | 16.7 | timeout |  |  |
| 500,000 | optimal | 1.350 | not run (failed at smaller n) |  |  |
| 500,000 | full | 3.124 | not run (failed at smaller n) |  |  |
| 500,000 | quick | 0.934 | 4.310 | 5x |  |
| 500,000 | subclass | 0.727 | 2.150 | 3x |  |
| 500,000 | cem | 0.252 | 0.720 | 3x |  |
| 500,000 | summary | 2.348 | 3.170 | 1x |  |
| 1,000,000 | nearest | 1.926 | 42.3 | 22x |  |
| 1,000,000 | nearest_caliper | 1.856 | 8.730 | 5x |  |
| 1,000,000 | nearest_ratio2 | 2.140 | 675.0 | 315x |  |
| 1,000,000 | nearest_replace | 1.583 | 3.780 | 2x |  |
| 1,000,000 | nearest_exact | 1.909 | 205.1 | 107x |  |
| 1,000,000 | nearest_mahal | 54.7 | not run (failed at smaller n) |  |  |
| 1,000,000 | optimal | 2.674 | not run (failed at smaller n) |  |  |
| 1,000,000 | full | 7.277 | not run (failed at smaller n) |  |  |
| 1,000,000 | quick | 1.871 | 9.730 | 5x |  |
| 1,000,000 | subclass | 1.402 | 4.180 | 3x |  |
| 1,000,000 | cem | 0.483 | 1.330 | 3x |  |
| 1,000,000 | summary | 5.042 | 6.550 | 1x |  |
