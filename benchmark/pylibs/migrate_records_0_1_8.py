"""One-time update of the stored comparison records to the 0.1.8 schema (kept for provenance).

The measurements are unchanged. The script:
- splits the aggregate status "out of memory" into "declined by the package (memory limit)"
  and "out of memory (failed allocation)", from the stored standard error of each cell;
- adds to per_process.csv one row for every failed attempt (attempt 1, process 0), with the
  standard error file in the archive; exit codes were not recorded in these runs (blank);
- adds per-row run metadata (library version, run date, Python, platform) from
  environment.json, and rewrites environment.json with a list of runs.
Usage: python migrate_records_0_1_8.py <results_paper/pylibs>
"""
import json
import pathlib
import sys
import tarfile

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from run_pylibs import classify  # noqa: E402

root = pathlib.Path(sys.argv[1])
agg = pd.read_csv(root / "results.csv")
per = pd.read_csv(root / "per_process.csv")
env = json.loads((root / "environment.json").read_text())
if "runs" in env:
    sys.exit("already migrated")

errs = {}
for arc in ("pylibs_stderr.tgz", "match_stream_stderr.tgz"):
    with tarfile.open(root / arc) as t:
        for m in t.getmembers():
            if m.isfile():
                errs[pathlib.PurePath(m.name).name] = (arc, t.extractfile(m).read().decode("utf-8", "replace"))

runs = [dict(date=env["date"], libraries=[k for k in ("fastmatchit", "pymatchit-causal",
             "cohortmatch", "psmpy", "pysmatch", "causalml")], sizes=[1000, 10000, 100000],
             python=env["python"], platform=env["platform"]),
        dict(date=env["date_match_stream"], libraries=["match-stream"], sizes=[1000, 10000, 100000],
             python=env["python"], platform=env["platform"])]
date_of = {lib: (env["date_match_stream"] if lib == "match-stream" else env["date"])
           for lib in agg.library.unique()}

new_rows = []
for i, r in agg.iterrows():
    if r.status == "ok":
        continue
    name = f"{r.library}_{r.method}_{r.n}_p0.stderr.txt"
    arc, err = errs.get(name, ("", ""))
    st = classify("timeout" if r.status == "timeout" else "out of memory", "", err)
    agg.loc[i, "status"] = st
    new_rows.append(dict(library=r.library, method=r.method, n=r.n, process=0, attempt=1,
                         status=st, stderr_file=f"{arc}:{name}" if arc else ""))
per["attempt"] = 1
per = pd.concat([per, pd.DataFrame(new_rows)], ignore_index=True)
for f in (agg, per):
    f["library_version"] = f.library.map(lambda k: env.get(k, ""))
    f["run_date"] = f.library.map(date_of)
    f["python"] = env["python"]
    f["platform"] = env["platform"]
    if "exit_code" not in f:
        f["exit_code"] = pd.NA
per = per.sort_values(["n", "library", "method", "process"], kind="stable")
agg.to_csv(root / "results.csv", index=False, lineterminator="\n")
per.to_csv(root / "per_process.csv", index=False, lineterminator="\n")
envd = {k: v for k, v in env.items() if not k.startswith("date")}
envd["runs"] = runs
(root / "environment.json").write_text(json.dumps(envd, indent=1))
print(agg.status.value_counts().to_string())
print(len(agg), "cells;", len(per), "attempt rows")
