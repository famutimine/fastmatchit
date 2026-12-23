"""Figure 3. Run from benchmark after make_data.py in an otherwise idle session."""
from pathlib import Path
import csv
import datetime
import hashlib
import json
import math
import os
import random
import shutil
import statistics
import subprocess
import sys
import time

import numpy as np
import psutil

import run_benchmark as rb

ROOT = Path(__file__).resolve().parent
SIZES = (1000, 10000, 100000, 500000, 1000000)
METHODS = list(json.loads((ROOT / "methods.json").read_text())["methods"])
LIMIT = 1200
GIB = 2**30


def trial(folder, src, key, side, block, order, env):
    tag = folder / f"{side}_{key}_{src.stem}_{block}"
    record = tag.with_suffix(".json")
    if record.exists():
        return json.loads(record.read_text())
    output = tag.with_suffix(".weights")
    cmd = ([sys.executable, "bench_py.py"] if side == "py" else
           ["Rscript", "--vanilla", "bench_r.R"])
    for _ in range(240):
        if psutil.virtual_memory().available >= 9 * GIB:
            break
        time.sleep(5)
    else:
        raise RuntimeError("Less than 9 GiB available before launch")
    before = low = psutil.virtual_memory().available
    start = time.monotonic()
    stamp = datetime.datetime.now().isoformat(timespec="seconds")
    print(stamp, tag.name, flush=True)
    status = None
    peak = 0
    with tag.with_suffix(".log").open("wb") as log:
        with subprocess.Popen(cmd + [src, key, output, "0"], cwd=ROOT, env=env,
                              stdout=log, stderr=subprocess.STDOUT) as child:
            proc = psutil.Process(child.pid)
            while child.poll() is None:
                available = psutil.virtual_memory().available
                low = min(low, available)
                try:
                    peak = max(peak, sum(x.memory_info().rss for x in
                                         [proc] + proc.children(recursive=True)))
                except psutil.NoSuchProcess:
                    pass
                if time.monotonic() - start > LIMIT:
                    status = "timeout"
                elif peak > 8 * GIB or available < GIB // 2:
                    status = "memory guard"
                if status:
                    rb._kill_tree(child)
                    break
                time.sleep(.2)
    rec = dict(start=stamp, side=side, method=key, block=block, order=order,
               n=int(src.stem.split("_")[-1]), exit_code=child.returncode,
               available_before=before, min_available=low, sampled_peak_rss=peak,
               process_seconds=time.monotonic()-start)
    if status is None and child.returncode:
        error = tag.with_suffix(".log").read_text(errors="replace").lower()
        if "vector memory limit" in error:
            status = "R heap limit"
        elif "cannot allocate" in error or "memoryerror" in error:
            status = "allocation failure"
        else:
            raise RuntimeError(f"See {tag}.log")
    if status is None:
        result = json.loads(output.read_text())
        weights = np.asarray(result["weights"], dtype=np.float64)
        first = float(result["first_seconds"])
        if not (len(weights) == rec["n"] and np.all(np.isfinite(weights)) and
                math.isfinite(first) and first >= 0 and result["n_matched"] == (weights > 0).sum()):
            raise ValueError(tag)
        rec.update(seconds=first, cpu=result["first_cpu"], matched=result["n_matched"],
                   pid=result["pid"], digest=hashlib.sha256(weights.tobytes()).hexdigest())
    rec["status"] = status or "ok"
    record.write_text(json.dumps(rec, indent=1))
    print(side, rec["status"], rec.get("seconds"), flush=True)
    return rec


def write_rows(dest, rows):
    keys = sorted(set().union(*(r.keys() for r in rows)))
    with dest.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(folder):
    import fastmatchit
    if fastmatchit.__version__ != "0.1.11":
        raise ValueError("Use fastmatchit 0.1.11")
    folder = folder.resolve()
    raw = folder / "raw"
    raw.mkdir(exist_ok=True, parents=True)
    env = rb.thread_env(1)
    env["R_MAX_VSIZE"] = "8G"
    versions = subprocess.check_output(["Rscript", "--vanilla", "-e",
        "stopifnot(mem.maxVSize() == 8192);cat(R.version.string, as.character(packageVersion('MatchIt')))"],
        env=env, text=True)
    info = dict(R=versions, fastmatchit=fastmatchit.__version__, python=sys.version.split()[0],
                seconds_limit=LIMIT, seed=112022, threads=1, data_sha256={})
    rng = random.Random(info["seed"])
    rows, attempts = [], []
    for n in SIZES:
        src = ROOT / "data_v2" / f"sim_{n}.csv"
        info["data_sha256"][src.name] = hashlib.sha256(src.read_bytes()).hexdigest()
        (folder / "environment.json").write_text(json.dumps(info, indent=2))
        keys = METHODS.copy()
        rng.shuffle(keys)
        for key in keys:
            sides = ["py", "r"]
            rng.shuffle(sides)
            runs = {lib: [] for lib in sides}
            for block in range(1, 4):
                for order, side in enumerate(sides):
                    if runs[side] and runs[side][-1]["status"] != "ok":
                        continue
                    rec = trial(raw, src, key, side, block, order, env)
                    runs[side].append(rec)
                    attempts.append(rec)
                sides.reverse()
            result = dict(n=n, method=key)
            for side, obs in runs.items():
                result[side+"_status"] = obs[-1]["status"]
                if len(obs) == 3 and obs[-1]["status"] == "ok":
                    result[side+"_seconds"] = statistics.median(x["seconds"] for x in obs)
                    result[side+"_matched"] = obs[-1]["matched"]
                    result[side+"_same_weights"] = len({x["digest"] for x in obs}) == 1
            if all(result[x+"_status"] == "ok" for x in sides):
                def weights(side):
                    path = raw / f"{side}_{key}_{src.stem}_3.weights"
                    return np.asarray(json.loads(path.read_text())["weights"])
                result["max_abs_weight_difference"] = float(np.abs(weights("py")-weights("r")).max())
            rows.append(result)
            write_rows(folder / "results.csv", rows)
            write_rows(folder / "attempts.csv", attempts)


if __name__ == "__main__":
    if os.name == "nt":
        import ctypes
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000001)
    main(Path(sys.argv[1]))

