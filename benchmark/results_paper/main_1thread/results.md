# fastmatchit vs R MatchIt: speed and agreement

Machine: AMD Ryzen 5 5600G with Radeon Graphics, 12 logical cores, 17.0 GB RAM; Windows-11-10.0.26300-SP0
Software: fastmatchit 0.1.5, Python 3.12.9, numba 0.68.1; R version 4.6.1 (2026-06-24 ucrt), MatchIt 4.8.2, optmatch 0.10.8
Date: 2026-12-16 06:06; R MatchIt results reused from the run of 2026-12-15 13:20 for n > 100,000

Threads: 1. Python runs per cell: 3 (median); R runs per cell: 3 up to n = 100,000, 1 above (median).

Times are seconds for one `matchit()` call, including propensity score estimation (the `summary` row times `summary()` alone). Python times are the median of repeated runs after a warm-up that compiles the Numba kernels. Data loading is excluded.

| n | method | fastmatchit (s) | R MatchIt (s) | speedup | agreement |
|---|---|---|---|---|---|
| 1,000 | nearest | 0.005 | 0.110 | 22x | identical weights |
| 1,000 | nearest_caliper | 0.005 | 0.110 | 23x | identical weights |
| 1,000 | nearest_ratio2 | 0.005 | 0.100 | 18x | identical weights |
| 1,000 | nearest_replace | 0.005 | 0.090 | 18x | identical weights |
| 1,000 | nearest_exact | 0.006 | 0.100 | 18x | identical weights |
| 1,000 | nearest_mahal | 0.007 | 0.120 | 18x | identical weights |
| 1,000 | optimal | 0.006 | 0.650 | 112x | total distance py/R = 0.998662 |
| 1,000 | full | 0.006 | 1.940 | 303x | total distance py/R = 0.981952 |
| 1,000 | quick | 0.006 | 0.120 | 22x | identical weights |
| 1,000 | subclass | 0.005 | 0.130 | 27x | identical weights |
| 1,000 | cem | 0.005 | 0.110 | 21x | identical weights |
| 1,000 | summary | 0.006 | 0.010 | 2x | identical weights |
| 10,000 | nearest | 0.014 | 0.150 | 11x | identical weights |
| 10,000 | nearest_caliper | 0.014 | 0.130 | 9x | identical weights |
| 10,000 | nearest_ratio2 | 0.015 | 0.190 | 13x | identical weights |
| 10,000 | nearest_replace | 0.013 | 0.140 | 10x | identical weights |
| 10,000 | nearest_exact | 0.016 | 0.160 | 10x | identical weights |
| 10,000 | nearest_mahal | 0.296 | 0.600 | 2x | identical weights |
| 10,000 | optimal | 0.025 | 6.470 | 259x | total distance py/R = 0.999196 |
| 10,000 | full | 0.029 | 148.0 | 5051x | total distance py/R = 0.709960 |
| 10,000 | quick | 0.015 | 0.180 | 12x | identical weights |
| 10,000 | subclass | 0.012 | 0.160 | 13x | identical weights |
| 10,000 | cem | 0.008 | 0.110 | 13x | identical weights |
| 10,000 | summary | 0.033 | 0.080 | 2x | identical weights |
| 100,000 | nearest | 0.134 | 0.660 | 5x | identical weights |
| 100,000 | nearest_caliper | 0.131 | 0.570 | 4x | identical weights |
| 100,000 | nearest_ratio2 | 0.146 | 5.670 | 39x | identical weights |
| 100,000 | nearest_replace | 0.125 | 0.500 | 4x | identical weights |
| 100,000 | nearest_exact | 0.140 | 1.250 | 9x | identical weights |
| 100,000 | nearest_mahal | 0.880 | 42.9 | 49x | identical weights |
| 100,000 | optimal | 0.223 | out of memory Execution halted |  |  |
| 100,000 | full | 0.400 | out of memory Execution halted |  |  |
| 100,000 | quick | 0.152 | 0.910 | 6x | identical weights |
| 100,000 | subclass | 0.115 | 0.570 | 5x | identical weights |
| 100,000 | cem | 0.046 | 0.220 | 5x | identical weights |
| 100,000 | summary | 0.397 | 0.680 | 2x | identical weights |
| 500,000 | nearest | 0.926 | 11.8 | 13x | identical weights |
| 500,000 | nearest_caliper | 0.935 | 3.040 | 3x | identical weights |
| 500,000 | nearest_ratio2 | 1.065 | 236.2 | 222x | identical weights |
| 500,000 | nearest_replace | 0.867 | 1.900 | 2x | identical weights |
| 500,000 | nearest_exact | 0.982 | 24.2 | 25x | identical weights |
| 500,000 | nearest_mahal | 16.7 | timeout |  |  |
| 500,000 | optimal | 1.351 | not run (failed at smaller n) |  |  |
| 500,000 | full | 3.170 | not run (failed at smaller n) |  |  |
| 500,000 | quick | 0.940 | 4.310 | 5x | identical weights |
| 500,000 | subclass | 0.710 | 2.150 | 3x | identical weights |
| 500,000 | cem | 0.252 | 0.720 | 3x | identical weights |
| 500,000 | summary | 2.421 | 3.170 | 1x | identical weights |
| 1,000,000 | nearest | 1.927 | 42.3 | 22x | identical weights |
| 1,000,000 | nearest_caliper | 1.889 | 8.730 | 5x | identical weights |
| 1,000,000 | nearest_ratio2 | 2.217 | 675.0 | 304x | identical weights |
| 1,000,000 | nearest_replace | 1.765 | 3.780 | 2x | identical weights |
| 1,000,000 | nearest_exact | 1.953 | 205.1 | 105x | identical weights |
| 1,000,000 | nearest_mahal | 54.2 | not run (failed at smaller n) |  |  |
| 1,000,000 | optimal | 2.639 | not run (failed at smaller n) |  |  |
| 1,000,000 | full | 7.373 | not run (failed at smaller n) |  |  |
| 1,000,000 | quick | 1.927 | 9.730 | 5x | identical weights |
| 1,000,000 | subclass | 1.438 | 4.180 | 3x | identical weights |
| 1,000,000 | cem | 0.495 | 1.330 | 3x | identical weights |
| 1,000,000 | summary | 4.997 | 6.550 | 1x | identical weights |
