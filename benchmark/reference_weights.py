"""Generate the R comparison weights, recording memory or time limits explicitly."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import psutil
import time


def main():
    root = Path(__file__).resolve().parent
    raw = root / "results/raw"
    raw.mkdir(parents=True, exist_ok=True)
    if "--remaining" not in sys.argv:
        for n in (1000, 10000, 100000):
            for design in ("nearest", "nearest_caliper", "nearest_ratio2", "nearest_replace",
                           "nearest_exact", "nearest_mahal", "optimal", "full", "subclass", "cem"):
                if n == 100000 and design in ("optimal", "full"):
                    continue
                subprocess.run(["Rscript", "bench_r.R", f"data_v2/sim_{n}.csv", design,
                                raw / f"r_{design}_{n}.json", "0"], cwd=root, timeout=1800, check=True)
        shutil.copyfile(root / "main_1thread/raw/py_full_10000.json", raw / "py_full_10000.json")
    env = dict(os.environ, R_MAX_VSIZE="8G")
    subprocess.run(["Rscript", "-e", "stopifnot(mem.maxVSize() == 8192)"], env=env, check=True)
    for design in ("optimal", "full"):
        # Allow the previous worker to exit and Windows to reclaim its pages.
        for _ in range(120):
            if psutil.virtual_memory().available >= 9 * 2**30:
                break
            time.sleep(5)
        else:
            raise RuntimeError("Less than 9 GiB available before R launch")
        before = minimum = psutil.virtual_memory().available
        peak = 0
        start = time.monotonic()
        dst = raw / f"r_{design}_100000.json"
        if dst.exists():
            raise FileExistsError(dst)
        log = raw / f"{design}_100000.log"
        with log.open("wb") as f:
            cmd = ["Rscript", "--vanilla", "bench_r.R", "data_v2/sim_100000.csv",
                   design, dst, "0"]
            with subprocess.Popen(cmd, cwd=root, env=env, stdout=f, stderr=subprocess.STDOUT) as worker:
                proc = psutil.Process(worker.pid)
                while worker.poll() is None:
                    avail = psutil.virtual_memory().available
                    minimum = min(avail, minimum)
                    group = [proc]
                    try:
                        group = [proc] + proc.children(recursive=True)
                        peak = max(peak, sum(job.memory_info().rss for job in group))
                    except psutil.NoSuchProcess:
                        pass
                    if avail < 512 * 2**20 or time.monotonic()-start > 1800:
                        code = 125 if avail < 512 * 2**20 else 124
                        for job in reversed(group):
                            try:
                                job.kill()
                            except psutil.NoSuchProcess:
                                pass
                        psutil.wait_procs(group, timeout=10)
                        break
                    time.sleep(0.1)
                else:
                    code = worker.returncode
        msg = log.read_text(errors="replace").lower()
        if code == 0 and dst.exists() and len(json.loads(dst.read_text())["weights"]) == 100000:
            status = "ok"
        elif code == 125:
            status = "system memory guard"
        elif code == 124:
            status = "timeout"
        elif "vector memory limit" in msg or "cannot allocate" in msg:
            status = "allocation failure"
        else:
            status = "unexpected result"
        result = dict(design=design, n=100000, vector_heap_limit_mib=8192, exit_code=code,
                      pid=worker.pid, available_before=before, min_available=minimum, peak_rss=peak,
                      process_seconds=time.monotonic()-start, status=status)
        log.with_suffix(".status.json").write_text(json.dumps(result, indent=2))
        print(result, flush=True)


if __name__ == "__main__":
    main()

