# Reproducing Table 10 and the additional checks

The comparison uses fastmatchit 0.1.11 and match-stream 0.1.0. The data are generated locally. Run the following from benchmark/head_to_head in a separate Python 3.12.9 environment on Windows.

    python -m pip install ../.. -r requirements.txt
    python summarize.py recorded

The last command checks the 42 primary and three Parquet process records, 24 comparison files, five common-score comparisons, ten change reports and within-package digest consistency. It requires the complete study record. It verifies the data digest, library and thread settings, completion, counts and balance, then writes trials.csv and table10_direct.tex. The JSON files contain matched counts, effective sizes, all standardized differences and digests. The .run files contain process exits and aggregate resource readings. Each .diff file compares two dense 22-million-element weight vectors by row. The publication omits the large weight arrays. The offline checks validate the stored reports and cannot independently recompute each element. To recompute the comparisons from raw weights, use a fresh extraction and run the following commands in order.

    python pilot_driver.py pilot
    python run.py mid
    python run.py check
    python run.py large
    python run.py disk
    python sensitivity.py
    python summarize.py

Keep all weight arrays through the final summarize.py command. The sensitivity script runs the five designs fixed before this run. Any newly observed discrepancy needs separate investigation. Use an otherwise idle machine with sufficient free disk space for the weight arrays and Parquet file (at least 25 GB suggested). The scripts run sequentially and skip completed attempts with a .run file. Use another clean extraction to start again. The 110,000-row exploratory pilot used the same matching worker. The protocol was fixed before the timed comparison. The later driver enforces a process-tree timeout. The memory statistic is peak_wset from the matching process, through weight extraction, in bytes. Recorded whole-system disk-read counters include unrelated activity and are not estimates of page-file traffic. The .run working-set sample extends into verification and is not the statistic in Table 10.

The operating system and study machine are described in the paper. Seeds, treatment allocation, controls, dynamic thread settings and selection of covariates are in big_data.py, run.py and worker.py. Prepared pandas and Polars frames contain the same modeled information. Timed work includes conversion of package output into dense unit weights. The extra Parquet runs include reading the prepared file and exclude writing it. Times in these separate runs are descriptive.

The common-score check follows an exploratory comparison and was specified before these trials. It fits one logistic score vector in fastmatchit and uses the same float64 vector in both packages for the five affected designs in block 1. It is an agreement diagnostic only. Recorded results are in recorded/common. A .change file compares a package with its own native-fit result. A .diff file compares packages. The SHA-256 for the common scores is in scores.json. Reproducing the diagnostic computes those scores again. Numerical ties may vary between systems.
