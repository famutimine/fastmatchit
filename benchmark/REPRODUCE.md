# Repeating the experiments with fastmatchit 0.1.11

Use a new working copy and a short path. Run the experiments sequentially. The complete study takes hours and can exhaust RAM or disk space. Reconstruction from records requires much less memory. See replication/README.md for that route and the R package checks.

Use Python 3.12.9 on Windows, the supplied software and replication/requirements-replication.txt. Run the following from the extracted root after activating the main environment. Rscript must be on PATH for R references. For the Linux ledger use the separate instructions in replication/README.md.

    python benchmark/inference/effect_coverage.py out/inference --reps 10000
    python benchmark/certificates/flow_example.py out/flow.json

Run the Table 10 study first using the separate environment and instructions in benchmark/head_to_head/README.md. Return to the main environment. Run the following commands from benchmark.

    python big/run_big.py --out out/big --timeout 3600
    python run_benchmark.py --threads 1 --skip-r --results main_1thread --timeout 3600 --repeats 3
    python run_benchmark.py --threads 0 --skip-r --results main_mt --timeout 3600 --repeats 3
    python regimes.py out/regimes --sizes 100000 1000000 --threads 1
    python cold_start.py

The main grids generate data_v2 using make_data.py. The generic protocol field in environment.json describes both branches of the grid runner. The --skip-r option was used in both grids. R reference weights are generated separately. The first and subsequent calls are summarized separately. Each process measures one first call and two subsequent calls, with batching for short calls. The second grid allows default thread counts. The large study has one process per configuration with a small warm-up. The regimes experiment changes the data and reports the second call. The cold-start experiment is supplementary and gives each method a private cache shared only between its two processes. It writes results_cold. Other Windows helper scripts support optional experiments and are unnecessary for these results.

## Reference weights and comparisons across Python packages

Still in benchmark, run the following script. It generates R weights for the same input files. The two 100,000-row R optimal and full matching jobs ran separately after the other comparisons. They used fresh processes with an 8 GiB vector heap limit, a minimum of 9 GiB free before each launch and a 512 MiB system memory stop. Both reached the configured vector limit. See results_paper/r_reference. This limit applies to the R vector heap and does not measure total RAM requirements. The script copies the 10,000-row full match from the single-thread grid for a separate optimality check.

    python reference_weights.py
    python verify_full_optimum.py 10000

Create and activate a separate Python 3.12.9 environment for the seven packages. The wheel of pysmatch 2.3.0 has a duplicate entry. Use pip for that package and apply the supplied Windows import repair. The repair does not change matching logic. The environment records list the installed versions.

    python -m pip install .. -r pylibs/requirements-pylibs.txt
    python -m pip install pysmatch==2.3.0
    python pylibs/fix_pysmatch_windows.py
    python pylibs/run_pylibs.py --out out/pylibs --r-raw results/raw --processes 3 --steady 2 --timeout 600

Each cell requests three processes and up to two further calls per process. A refusal, allocation failure, timeout or unattempted larger size is distinct from a completed fit. See per_process.csv and the stderr files under results_paper/pylibs. Read the recorded status and the allocation request before interpreting failures. Table 9 compares outcomes for nearest neighbor at 10,000 and 100,000 rows. No cross-package timing ratios are calculated from these records. The R process times are reference-generation details. The Python scaling grids deliberately omit R timings.

The study ships aggregate measurements, diagnostic records and failure logs. Regenerating individual weight vectors requires rerunning the programs. Do not merge newly measured cells into results_paper when checking the original displays.

## Paired R and Python comparison for Figure 3

From benchmark, after generating all five data_v2 files with run_benchmark.py, run the following command in a new output folder. Use the main Windows environment and Rscript on PATH.

    python paired_grid.py out/paired

The study used the same CSV files as Table 6. Each method and size has its own randomized starting order and up to three blocks with alternating order. Both packages have a 1,200-second process limit. A failed side stops for the current cell only. Each separate worker measures its first call after import and loading. The summary worker prepares its match before timing. The script requests one numerical thread, checks for at least 9 GiB available before launch and monitors resident memory at roughly 0.2-second intervals. It stops a worker above 8 GiB sampled process-tree RSS or below 512 MiB available on the system. R also has an explicit 8 GiB vector heap limit. The two memory measures differ. A heap refusal does not imply that physical memory ran out. Input hashes, process records and statuses are in results_paper/paired. A comparison of weights uses the last completed block on each side. For summary this checks the underlying match. Plotting uses the median only when all three observations exist. Do not interpret missing times as speed ratios.

The data generator, reference, comparison and timing scripts write large intermediate files. Use a fresh directory to start again. To restore only Figure 3 without timing, run python plot_paper_figure.py from benchmark with the supplied results_paper directory.

## Timing and validation builds

The timed 0.1.11 runs preceded a correction to Cauchit score fitting. None of the timed designs uses this link. The corrected build supplies the R comparison ledgers and the decision checks. To compare final weights with the timed records, regenerate data_v2 as described in the benchmark guide. From benchmark, run python verify_weights.py PATH_TO_COMPARISON_PYTHON NEW_OUTPUT_DIRECTORY with the main environment. Install the supplied build in both environments. Use an empty output directory. This check compares the third paired block and the first large trial without replacing timing observations. See tests/validation/README.md at the project root for the decision checks.
